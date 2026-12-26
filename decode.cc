/*
OFDM modem decoder

Copyright 2021 Ahmet Inan <inan@aicodix.de>
*/

#include <algorithm>
#include <iostream>
#include <cassert>
#include <cstdint>
#include <cmath>
namespace DSP { using std::abs; using std::min; using std::cos; using std::sin; }
#include "bip_buffer.hh"
#include "theil_sen.hh"
#include "xorshift.hh"
#include "frequency_sync.hh"
#include "complex.hh"
#include "decibel.hh"
#include "blockdc.hh"
#include "hilbert.hh"
#include "phasor.hh"
#include "bitman.hh"
#include "wav.hh"
#include "pcm.hh"
#include "fft.hh"
#include "mls.hh"
#include "crc.hh"
#include "osd.hh"
#include "psk.hh"
#include "polar_tables.hh"
#include "polar_helper.hh"
#include "polar_encoder.hh"
#include "polar_list_decoder.hh"

void base37_decoder(char *str, long long int val, int len)
{
	for (int i = len-1; i >= 0; --i, val /= 37)
		str[i] = " 0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"[val%37];
}

template <typename value, typename cmplx, int rate>
struct Decoder
{
	typedef int16_t code_type;
	typedef SIMD<code_type, 32> mesg_type;
	typedef DSP::Const<value> Const;
	static const int symbol_len = (1280 * rate) / 8000;
	static const int filter_len = (((21 * rate) / 8000) & ~3) | 1;
	static const int guard_len = symbol_len / 8;
	static const int data_bits = 43040;
	static const int crc_bits = data_bits + 32;
	static const int mod_min = 2;
	static const int mod_max = 3;
	static const int cons_max = 64800 / mod_min;
	static const int cols_min = 256;
	static const int cols_max = 512;
	static const int rows_max = cons_max / cols_min;
	static const int mls0_len = 127;
	static const int mls0_off = - mls0_len + 1;
	static const int mls0_poly = 0b10001001;
	static const int mls1_len = 255;
	static const int mls1_off = - mls1_len / 2;
	static const int mls1_poly = 0b100101011;
	static const int buffer_len = 6 * (symbol_len + guard_len);
	static const int search_pos = buffer_len - 4 * (symbol_len + guard_len);
	DSP::ReadPCM<value> *pcm;
	DSP::FastFourierTransform<symbol_len, cmplx, -1> fwd;
	DSP::BlockDC<value, value> blockdc;
	DSP::Hilbert<cmplx, filter_len> hilbert;
	DSP::BipBuffer<cmplx, buffer_len> input_hist;
	DSP::TheilSenEstimator<value, cols_max> tse;
	FrequencySync<value, cmplx, search_pos, symbol_len/2, guard_len> sync;
	CODE::CRC<uint16_t> crc0;
	CODE::CRC<uint32_t> crc1;
	CODE::OrderedStatisticsDecoder<255, 71, 4> osddec;
	CODE::PolarEncoder<mesg_type> polarenc;
	CODE::PolarListDecoder<mesg_type, 16> polardec;
	int8_t genmat[255*71];
	mesg_type mesg[44096], mess[65536];
	code_type code[65536];
	cmplx cons[cons_max], prev[cols_max];
	cmplx fdom[symbol_len], tdom[symbol_len];
	value index[cols_max], phase[cols_max];
	value cfo_rad, sfo_rad;
	const uint32_t *frozen_bits;
	int code_order;
	int symbol_pos;
	int oper_mode;
	int mod_bits;
	int cons_cnt;
	int cons_cols;
	int cons_bits;
	int mesg_bits;

	static int bin(int carrier)
	{
		return (carrier + symbol_len) % symbol_len;
	}
	static int nrz(bool bit)
	{
		return 1 - 2 * bit;
	}
	const cmplx *mls0_seq()
	{
		CODE::MLS seq0(mls0_poly);
		for (int i = 0; i < symbol_len/2; ++i)
			fdom[i] = 0;
		for (int i = 0; i < mls0_len; ++i)
			fdom[(i+mls0_off/2+symbol_len/2)%(symbol_len/2)] = nrz(seq0());
		return fdom;
	}
	void lengthen()
	{
		int code_bits = 1 << code_order;
		for (int i = code_bits-1, j = cons_bits-1, k = mesg_bits-1; i >= 0; --i)
			if ((frozen_bits[i/32] >> (i%32)) & 1 || k-- < crc_bits)
				code[i] = code[j--];
			else
				code[i] = CODE::PolarHelper<code_type>::quant(32767);
	}
	void systematic()
	{
		polarenc(mess, mesg, frozen_bits, code_order);
		int code_bits = 1 << code_order;
		for (int i = 0, j = 0; i < code_bits && j < mesg_bits; ++i)
			if (!((frozen_bits[i/32] >> (i%32)) & 1))
				mesg[j++] = mess[i];
	}
	cmplx mod_map(code_type *b)
	{
		switch (mod_bits) {
		case 2:
			return PhaseShiftKeying<4, cmplx, code_type>::map(b);
		case 3:
			return PhaseShiftKeying<8, cmplx, code_type>::map(b);
		}
		return 0;
	}
	void mod_hard(code_type *b, cmplx c)
	{
		switch (mod_bits) {
		case 2:
			PhaseShiftKeying<4, cmplx, code_type>::hard(b, c);
			break;
		case 3:
			PhaseShiftKeying<8, cmplx, code_type>::hard(b, c);
			break;
		}
	}
	void mod_soft(code_type *b, cmplx c, value precision)
	{
		switch (mod_bits) {
		case 2:
			PhaseShiftKeying<4, cmplx, code_type>::soft(b, c, precision);
			break;
		case 3:
			PhaseShiftKeying<8, cmplx, code_type>::soft(b, c, precision);
			break;
		}
	}
	const cmplx *next_sample()
	{
		cmplx tmp;
		pcm->read(reinterpret_cast<value *>(&tmp), 1);
		if (pcm->channels() == 1)
			tmp = hilbert(blockdc(tmp.real()));
		return input_hist(tmp);
	}
	bool prepare()
	{
		switch (oper_mode) {
		case 6:
			cons_cols = 432;
			mod_bits = 3;
			code_order = 16;
			cons_bits = 64800;
			mesg_bits = 43808;
			frozen_bits = frozen_64800_43072;
			break;
		case 7:
			cons_cols = 400;
			mod_bits = 3;
			code_order = 16;
			cons_bits = 64800;
			mesg_bits = 43808;
			frozen_bits = frozen_64800_43072;
			break;
		case 8:
			cons_cols = 400;
			mod_bits = 2;
			code_order = 16;
			cons_bits = 64800;
			mesg_bits = 43808;
			frozen_bits = frozen_64800_43072;
			break;
		case 9:
			cons_cols = 360;
			mod_bits = 2;
			code_order = 16;
			cons_bits = 64800;
			mesg_bits = 43808;
			frozen_bits = frozen_64800_43072;
			break;
		case 10:
			cons_cols = 512;
			mod_bits = 3;
			code_order = 16;
			cons_bits = 64512;
			mesg_bits = 44096;
			frozen_bits = frozen_64512_43072;
			break;
		case 11:
			cons_cols = 384;
			mod_bits = 3;
			code_order = 16;
			cons_bits = 64512;
			mesg_bits = 44096;
			frozen_bits = frozen_64512_43072;
			break;
		case 12:
			cons_cols = 384;
			mod_bits = 2;
			code_order = 16;
			cons_bits = 64512;
			mesg_bits = 44096;
			frozen_bits = frozen_64512_43072;
			break;
		case 13:
			cons_cols = 256;
			mod_bits = 2;
			code_order = 16;
			cons_bits = 64512;
			mesg_bits = 44096;
			frozen_bits = frozen_64512_43072;
			break;
		default:
			return false;
		}
		cons_cnt = cons_bits / mod_bits;
		return true;
	}
	Decoder(uint8_t *out, int *len, DSP::ReadPCM<value> *pcm, int skip_count) :
		pcm(pcm), sync(mls0_seq()), crc0(0xA8F4), crc1(0xD419CC15)
	{
		CODE::BoseChaudhuriHocquenghemGenerator<255, 71>::matrix(genmat, true, {
			0b100011101, 0b101110111, 0b111110011, 0b101101001,
			0b110111101, 0b111100111, 0b100101011, 0b111010111,
			0b000010011, 0b101100101, 0b110001011, 0b101100011,
			0b100011011, 0b100111111, 0b110001101, 0b100101101,
			0b101011111, 0b111111001, 0b111000011, 0b100111001,
			0b110101001, 0b000011111, 0b110000111, 0b110110001});

		blockdc.samples(2*(symbol_len+guard_len));
		DSP::Phasor<cmplx> osc;
		const cmplx *buf;
		bool okay;
		do {
			okay = false;
			do {
				if (!pcm->good())
					return;
				buf = next_sample();
			} while (!sync(buf));

			symbol_pos = sync.symbol_pos;
			cfo_rad = sync.cfo_rad;
			std::cerr << "symbol pos: " << symbol_pos << std::endl;
			std::cerr << "coarse cfo: " << cfo_rad * (rate / Const::TwoPi()) << " Hz " << std::endl;

			osc.omega(-cfo_rad);
			for (int i = 0; i < symbol_len; ++i)
				tdom[i] = buf[i+symbol_pos+(symbol_len+guard_len)] * osc();
			fwd(fdom, tdom);
			CODE::MLS seq1(mls1_poly);
			for (int i = 0; i < mls1_len; ++i)
				fdom[bin(i+mls1_off)] *= nrz(seq1());
			int8_t soft[mls1_len];
			uint8_t data[(mls1_len+7)/8];
			// dividing by the tone before amplifies its noise where it came out weak, so take curr * conj(prev)
			// instead, which weighs each tone by its power, normalized to keep the average soft bit
			value sum = 0;
			for (int i = 0; i < mls1_len; ++i)
				sum += norm(fdom[bin(i-1+mls1_off)]);
			for (int i = 0; i < mls1_len; ++i)
				soft[i] = quantize<int8_t>(value(16), sum > 0 ? (fdom[bin(i+mls1_off)] * conj(fdom[bin(i-1+mls1_off)])).real() * mls1_len / sum : value(0));
			bool unique = osddec(data, soft, genmat);
			if (!unique) {
				std::cerr << "OSD error." << std::endl;
				continue;
			}
			uint64_t md = 0;
			for (int i = 0; i < 55; ++i)
				md |= (uint64_t)CODE::get_be_bit(data, i) << i;
			uint16_t cs = 0;
			for (int i = 0; i < 16; ++i)
				cs |= (uint16_t)CODE::get_be_bit(data, i+55) << i;
			crc0.reset();
			if (crc0(md<<9) != cs) {
				std::cerr << "header CRC error." << std::endl;
				continue;
			}
			oper_mode = md & 255;
			if (!prepare()) {
				std::cerr << "operation mode " << oper_mode << " unsupported." << std::endl;
				continue;
			}
			std::cerr << "oper mode: " << oper_mode << std::endl;
			if ((md>>8) == 0 || (md>>8) >= 129961739795077L) {
				std::cerr << "call sign unsupported." << std::endl;
				continue;
			}
			char call_sign[10];
			base37_decoder(call_sign, md>>8, 9);
			call_sign[9] = 0;
			std::cerr << "call sign: " << call_sign << std::endl;
			okay = true;
		} while (!okay || skip_count--);

		int cons_rows = cons_cnt / cons_cols;
		int code_off = - cons_cols / 2;

		for (int i = 0; i < symbol_pos+2*(symbol_len+guard_len); ++i)
			buf = next_sample();
		for (int i = 0; i < symbol_len; ++i)
			tdom[i] = buf[i] * osc();
		for (int i = 0; i < guard_len; ++i)
			osc();
		fwd(fdom, tdom);
		// dividing by the tone of the symbol before amplifies its noise where it came out weak, so take
		// curr * conj(prev), which weighs each tone by its power. One scale for the whole frame, from the
		// power of the tones of the preamble, as normalizing each symbol by its own power undoes that
		// weighting across the symbols of the long frames on fading channels
		value sum_power = 0;
		for (int i = 0; i < cons_cols; ++i)
			sum_power += norm(fdom[bin(i+code_off)]);
		value frame_scale = sum_power > 0 ? cons_cols / sum_power : 0;
		// the timing drifts by the SFO, which turns the phase of the tones by a slope, and the window may
		// have moved by whole samples since the last symbol, which turns them by the CFO too. Take off what
		// is predicted, as the phase against the nearest constellation points wraps at larger slopes, and
		// the Theil-Sen estimator then gets it wrong. What is left of the slope corrects the prediction, and
		// the window moves whenever it is half a sample off
		int timing_shift = 0;
		value timing_error = 0, timing_drift = 0, sum_yint = 0;
		std::cerr << "demod ";
		for (int j = 0; j < cons_rows; ++j) {
			for (int i = 0; i < symbol_len+guard_len+timing_shift; ++i)
				buf = next_sample();
			for (int i = 0; i < symbol_len; ++i)
				tdom[i] = buf[i] * osc();
			for (int i = 0; i < guard_len; ++i)
				osc();
			for (int i = 0; i < cons_cols; ++i)
				prev[i] = fdom[bin(i+code_off)];
			fwd(fdom, tdom);
			value predicted = timing_drift - timing_shift;
			for (int i = 0; i < cons_cols; ++i)
				cons[cons_cols*j+i] = frame_scale * (fdom[bin(i+code_off)] * conj(prev[i])) *
					DSP::polar<value>(1, (i+code_off) * predicted * Const::TwoPi() / symbol_len - timing_shift * cfo_rad);
			// the magnitude of the product is the power of the tone, and the phase of a weak one is mostly noise,
			// which pulls the timing off under SFO, so only the stronger half of the tones goes into the estimate
			for (int i = 0; i < cons_cols; ++i)
				index[i] = norm(cons[cons_cols*j+i]);
			value limit = DSP::quick_select(index, cons_cols / 2, cons_cols);
			int count = 0;
			for (int i = 0; i < cons_cols; ++i) {
				if (norm(cons[cons_cols*j+i]) > limit) {
					code_type tmp[mod_max];
					mod_hard(tmp, cons[cons_cols*j+i]);
					index[count] = i + code_off;
					phase[count] = arg(cons[cons_cols*j+i] * conj(mod_map(tmp)));
					++count;
				}
			}
			tse.compute(index, phase, count);
			sum_yint += tse.yint();
			for (int i = 0; i < cons_cols; ++i)
				cons[cons_cols*j+i] *= DSP::polar<value>(1, -tse(i+code_off));
			value residual = - tse.slope() * symbol_len / Const::TwoPi();
			timing_error += predicted + residual;
			timing_drift += value(0.25) * residual;
			timing_shift = std::nearbyint(timing_error + timing_drift);
			std::cerr << ".";
		}
		std::cerr << " done" << std::endl;
		sfo_rad = Const::TwoPi() * timing_drift / (symbol_len+guard_len);
		cfo_rad += sum_yint / cons_rows / (symbol_len+guard_len);
		std::cerr << "coarse sfo: " << 1000000 * sfo_rad / Const::TwoPi() << " ppm" << std::endl;
		std::cerr << "finer cfo: " << cfo_rad * (rate / Const::TwoPi()) << " Hz " << std::endl;
		std::cerr << "Es/N0 (dB):";
		value sp = 0, np = 0;
		for (int j = 0; j < cons_rows; ++j) {
			for (int i = 0; i < cons_cols; ++i) {
				code_type tmp[mod_max];
				mod_hard(tmp, cons[cons_cols*j+i]);
				cmplx hard = mod_map(tmp);
				cmplx error = cons[cons_cols*j+i] - hard;
				sp += norm(hard);
				np += norm(error);
			}
			value precision = sp / np;
			value snr = DSP::decibel(precision);
			std::cerr << " " << snr;
			// a fixed precision, as the product already carries the power of each tone, which maps the
			// average tone to about 127 in QPSK and 69 in 8PSK, leaving int16_t room for the strong ones
			for (int i = 0; i < cons_cols; ++i)
				mod_soft(code+mod_bits*(cons_cols*j+i), cons[cons_cols*j+i], 90);
		}
		std::cerr << std::endl;
		lengthen();
		polardec(nullptr, mesg, code, frozen_bits, code_order);
		systematic();
		int best = -1;
		for (int k = 0; k < mesg_type::SIZE; ++k) {
			crc1.reset();
			for (int i = 0; i < crc_bits; ++i)
				crc1(mesg[i].v[k] < 0);
			if (crc1() == 0) {
				best = k;
				break;
			}
		}
		if (best < 0) {
			std::cerr << "payload decoding error." << std::endl;
			return;
		}
		int flips = 0;
		for (int i = 0, j = 0; i < data_bits; ++i, ++j) {
			while ((frozen_bits[j / 32] >> (j % 32)) & 1)
				++j;
			bool received = code[j] < 0;
			bool decoded = mesg[i].v[best] < 0;
			flips += received != decoded;
			CODE::set_le_bit(out, i, decoded);
		}
		std::cerr << "bit flips: " << flips << std::endl;
		*len = data_bits / 8;
	}
};

int main(int argc, char **argv)
{
	if (argc < 3 || argc > 4) {
		std::cerr << "usage: " << argv[0] << " OUTPUT INPUT [SKIP]" << std::endl;
		return 1;
	}

	typedef float value;
	typedef DSP::Complex<value> cmplx;

	const char *output_name = argv[1];
	if (output_name[0] == '-' && output_name[1] == 0)
		output_name = "/dev/stdout";
	const char *input_name = argv[2];
	if (input_name[0] == '-' && input_name[1] == 0)
		input_name = "/dev/stdin";

	DSP::ReadWAV<value> input_file(input_name);

	if (input_file.channels() < 1 || input_file.channels() > 2) {
		std::cerr << "Only real or analytic signal (one or two channels) supported." << std::endl;
		return 1;
	}

	int skip_count = 0;
	if (argc > 3)
		skip_count = std::atoi(argv[3]);

	const int data_max = 43040 / 8;
	uint8_t *output_data = new uint8_t[data_max];
	int data_len = 0;

	switch (input_file.rate()) {
	case 8000:
		delete new Decoder<value, cmplx, 8000>(output_data, &data_len, &input_file, skip_count);
		break;
	case 16000:
		delete new Decoder<value, cmplx, 16000>(output_data, &data_len, &input_file, skip_count);
		break;
	case 44100:
		delete new Decoder<value, cmplx, 44100>(output_data, &data_len, &input_file, skip_count);
		break;
	case 48000:
		delete new Decoder<value, cmplx, 48000>(output_data, &data_len, &input_file, skip_count);
		break;
	default:
		std::cerr << "Unsupported sample rate." << std::endl;
		return 1;
	}

	if (!data_len) {
		std::cerr << "nothing decoded." << std::endl;
		return 1;
	}

	std::ofstream output_file(output_name, std::ios::binary | std::ios::trunc);
	if (output_file.fail()) {
		std::cerr << "Couldn't open file \"" << output_name << "\" for writing." << std::endl;
		return 1;
	}
	CODE::Xorshift32 scrambler;
	for (int i = 0; i < data_len; ++i)
		output_data[i] ^= scrambler();
	for (int i = 0; i < data_len; ++i)
		output_file.put(output_data[i]);
	delete []output_data;
	return 0;
}

