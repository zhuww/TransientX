#include <algorithm>
#include <cerrno>
#include <cstring>
#include <iostream>
#include <vector>
#include <unistd.h>
#include <fcntl.h>
#include <sys/stat.h>

#include "logging.h"
#include "mjd.h"
#include "utils.h"
#include "streaming_filterbank_reader.h"

namespace
{
	long int header_payload_bytes(const std::string &token)
	{
		if (token=="az_start" || token=="za_start" || token=="src_raj" ||
			token=="src_dej" || token=="tstart" || token=="tsamp" ||
			token=="period" || token=="fch1" || token=="foff" ||
			token=="fchannel" || token=="refdm" || token=="refrm")
		{
			return 8;
		}
		if (token=="nchans" || token=="telescope_id" || token=="machine_id" ||
			token=="data_type" || token=="ibeam" || token=="nbeams" ||
			token=="nbits" || token=="barycentric" || token=="pulsarcentric" ||
			token=="nbins" || token=="nsamples" || token=="nifs" || token=="npuls")
		{
			return 4;
		}
		return 0;
	}

	bool read_header_token(FILE *file, std::string &token)
	{
		int character_count = 0;
		if (std::fread(&character_count, sizeof(int), 1, file) != 1)
		{
			return false;
		}
		if (character_count < 1 || character_count > 1000000)
		{
			return false;
		}
		token.resize(character_count);
		if (std::fread(&token[0], character_count, 1, file) != 1)
		{
			return false;
		}
		return true;
	}
}

StreamingFilterbankReader::StreamingFilterbankReader() : filename("")
{
	header_ready = false;
	header_error = false;
	stop_on_eof = false;
	stop_control = NULL;
	rows_consumed = 0;
}

StreamingFilterbankReader::~StreamingFilterbankReader()
{
}

void StreamingFilterbankReader::check()
{
	if (fnames.size() != 1)
	{
		std::cerr<<"Streaming mode requires exactly one input file"<<std::endl;
		exit(1);
	}
	filename = fnames[0];
	header_ready = false;
	header_error = false;
	rows_consumed = 0;
}

bool StreamingFilterbankReader::header_complete(size_t &header_bytes) const
{
	FILE *file = std::fopen(filename.c_str(), "rb");
	if (file == NULL)
	{
		return false;
	}

	std::string token;
	if (!read_header_token(file, token) || token != "HEADER_START")
	{
		std::fclose(file);
		return false;
	}

	while (true)
	{
		if (!read_header_token(file, token))
		{
			std::fclose(file);
			return false;
		}
		if (token == "HEADER_END")
		{
			long int position = std::ftell(file);
			std::fclose(file);
			if (position < 0)
			{
				return false;
			}
			header_bytes = (size_t)position;
			return true;
		}
		if (token == "rawdatafile" || token == "source_name")
		{
			std::string value;
			if (!read_header_token(file, value))
			{
				std::fclose(file);
				return false;
			}
			continue;
		}
		long int payload = header_payload_bytes(token);
		if (payload > 0)
		{
			std::vector<char> skipped(payload);
			if (std::fread(skipped.data(), payload, 1, file) != 1)
			{
				std::fclose(file);
				return false;
			}
		}
	}
}

void StreamingFilterbankReader::read_header()
{
	if (filename.empty())
	{
		std::cerr<<"No streaming input file"<<std::endl;
		exit(1);
	}

	size_t header_bytes = 0;
	while (!header_complete(header_bytes))
	{
		if (stop_control != NULL && stop_control->stop_requested())
		{
			return;
		}
		if (stop_on_eof)
		{
			std::cerr<<"Incomplete or missing filterbank header in "<<filename<<std::endl;
			header_error = true;
			return;
		}
		usleep(20000);
	}

	fil.filename = filename;
	if (!fil.read_header())
	{
		std::cerr<<"Failed to read filterbank header from "<<filename<<std::endl;
		exit(1);
	}

	if (beam.empty())
	{
		beam = std::to_string(fil.ibeam);
	}
	if (source_name.empty() && std::strcmp(fil.source_name, "") != 0)
	{
		source_name = fil.source_name;
	}
	if (telescope.empty())
	{
		get_telescope_name(fil.telescope_id, telescope);
	}
	if (ra.empty() || dec.empty())
	{
		get_s_radec(fil.src_raj, fil.src_dej, ra, dec);
	}

	header_size = fil.header_size;
	nchans = fil.nchans;
	tsamp = fil.tsamp;
	nifs = fil.nifs;
	nbits = fil.nbits;
	start_mjd = MJD(fil.tstart);
	frequencies.resize(nchans, 0.);
	std::memcpy(frequencies.data(), fil.frequency_table, sizeof(double)*nchans);
	header_ready = true;
}

void StreamingFilterbankReader::skip_head()
{
	if (skip_start != 0)
	{
		std::cerr<<"Streaming mode does not support a nonzero start jump"<<std::endl;
		exit(1);
	}
}

size_t StreamingFilterbankReader::read_available(float *destination, size_t max_rows)
{
	if (!header_ready || max_rows == 0)
	{
		return 0;
	}
	if (nbits != 8 && nbits != 32)
	{
		std::cerr<<"Streaming mode supports 8-bit and 32-bit filterbank data only"<<std::endl;
		exit(1);
	}

	size_t bytes_per_sample = (size_t)(nbits/8);
	size_t bytes_per_row = (size_t)nifs*(size_t)nchans*bytes_per_sample;

	int file_descriptor = open(filename.c_str(), O_RDONLY);
	if (file_descriptor < 0)
	{
		return 0;
	}
	struct stat file_status;
	if (fstat(file_descriptor, &file_status) != 0)
	{
		close(file_descriptor);
		return 0;
	}
	if (file_status.st_size <= (off_t)header_size)
	{
		close(file_descriptor);
		return 0;
	}

	size_t complete_rows = (size_t)(file_status.st_size-(off_t)header_size)/bytes_per_row;
	if (complete_rows <= rows_consumed)
	{
		close(file_descriptor);
		return 0;
	}

	size_t requested_rows = std::min(max_rows, complete_rows-rows_consumed);
	size_t requested_bytes = requested_rows*bytes_per_row;
	std::vector<unsigned char> raw(requested_bytes);

	size_t received_bytes = 0;
	off_t data_offset = (off_t)header_size+(off_t)(rows_consumed*bytes_per_row);
	while (received_bytes < requested_bytes)
	{
		ssize_t result = pread(file_descriptor, raw.data()+received_bytes,
			requested_bytes-received_bytes, data_offset+(off_t)received_bytes);
		if (result < 0)
		{
			if (errno == EINTR)
			{
				continue;
			}
			break;
		}
		if (result == 0)
		{
			break;
		}
		received_bytes += (size_t)result;
	}
	close(file_descriptor);

	size_t returned_rows = received_bytes/bytes_per_row;
	if (returned_rows == 0)
	{
		return 0;
	}

	for (size_t i=0; i<returned_rows; i++)
	{
		for (size_t j=0; j<(size_t)nchans; j++)
		{
			if (nbits == 8)
			{
				const unsigned char *row = raw.data()+i*bytes_per_row;
				float value = (float)row[j];
				if (nifs > 1 && sumif)
				{
					value += (float)row[(size_t)nchans+j];
				}
				destination[i*(size_t)nchans+j] = value;
			}
			else
			{
				const unsigned char *row = raw.data()+i*bytes_per_row;
				float value = 0.;
				std::memcpy(&value, row+j*sizeof(float), sizeof(float));
				if (nifs > 1 && sumif)
				{
					float second = 0.;
					std::memcpy(&second, row+((size_t)nchans+j)*sizeof(float), sizeof(float));
					value += second;
				}
				destination[i*(size_t)nchans+j] = value;
			}
		}
	}

	rows_consumed += returned_rows;
	return returned_rows;
}

size_t StreamingFilterbankReader::read_data(DataBuffer<float> &databuffer, size_t ndump, bool virtual_reading)
{
	(void)virtual_reading;
	if (databuffer.buffer.empty())
	{
		return 0;
	}
	size_t rows = read_available(databuffer.buffer.data(), ndump);
	databuffer.nsamples = (long int)rows;
	return rows;
}

size_t StreamingFilterbankReader::read_data(DataBuffer<unsigned char> &databuffer, size_t ndump, bool virtual_reading)
{
	(void)databuffer;
	(void)ndump;
	(void)virtual_reading;
	return 0;
}
