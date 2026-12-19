#ifndef STREAMING_FILTERBANK_READER_H_
#define STREAMING_FILTERBANK_READER_H_

#include <string>

#include "psrdatareader.h"
#include "filterbank.h"
#include "streaming_blocks.h"

/** Filterbank reader for a single growing file.
 *
 * It keeps its own byte offset and reads only complete sample rows. A short or
 * temporarily empty file is not treated as end of stream; the driver decides
 * when to stop and finalize.
 */
class StreamingFilterbankReader : public PSRDataReader
{
public:
	StreamingFilterbankReader();
	~StreamingFilterbankReader();
	void check();
	void read_header();
	void skip_head();
	size_t read_data(DataBuffer<float> &databuffer, size_t ndump, bool virtual_reading = false);
	size_t read_data(DataBuffer<unsigned char> &databuffer, size_t ndump, bool virtual_reading = false);
	MJD get_start_mjd_curfile(){return start_mjd;}
	double get_tsamp_curfile(){return tsamp;}
	size_t get_count_curfile(){return rows_consumed;}
	size_t get_count(){return rows_consumed;}
	size_t get_ifile(){return 0;}
	size_t get_ifile_ordered(){return 0;}
	void get_filterbank_template(Filterbank &filtem){filtem = fil;}
	size_t read_available(float *destination, size_t max_rows);
	bool header_complete(size_t &header_bytes) const;
	bool header_ready;
	bool header_error;
	bool stop_on_eof;
	const StreamingStopControl *stop_control;
	size_t rows_consumed;
private:
	Filterbank fil;
	std::string filename;
};
#endif /* STREAMING_FILTERBANK_READER_H_ */
