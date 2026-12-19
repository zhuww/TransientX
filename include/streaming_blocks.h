#ifndef STREAMING_BLOCKS_H_
#define STREAMING_BLOCKS_H_

#include <csignal>
#include <random>
#include <string>
#include <vector>

#include "streamcandidate.h"

/** Explicit stop request for a streaming run.
 *
 * A request arrives through a signal or through the existence of a stop
 * marker file. The marker is polled by the driver; the signal handler only
 * sets a flag.
 */
class StreamingStopControl
{
public:
	StreamingStopControl();
	void install_signal_handlers();
	void set_stop_file(const std::string &path);
	bool stop_requested() const;
private:
	std::string stop_file;
};

/** Description of one block emitted by StreamingBlockEngine.
 *
 * Sample indices are raw input samples relative to the start of the stream.
 * primary is the range owned by this block. carry is the real suffix of the
 * stream immediately before primary and is the overlap context of the block.
 * Padded blocks have an empty primary range.
 */
struct StreamBlockInfo
{
	long int sequence;
	long int block_first_sample;
	long int primary_first_sample;
	long int primary_samples;
	long int carry_first_sample;
	long int carry_samples;
	long int block_samples;
	bool padded;
	bool stop_block;
	bool drain_block;
};

/** Block seam between a growing raw sample source and the search pipeline.
 *
 * push appends complete raw sample rows. has_block reports full blocks and,
 * after stop, the final partial block. stop never makes a temporarily short
 * stream finalize on its own: the caller decides when the stream ends.
 * Padded final and drain blocks use deterministic Gaussian noise with one
 * random stream seeded with 0x54585431.
 */
class StreamingBlockEngine
{
public:
	StreamingBlockEngine(long int block_samples, long int channels, long int carry_samples);
	bool push(const float *rows, long int row_count);
	void end_of_stream();
	void stop();
	bool has_block() const;
	bool next_block(float *destination, StreamBlockInfo &info);
	bool can_drain() const;
	bool make_drain_block(float *destination, StreamBlockInfo &info);
	long int real_samples() const {return real_count;}
	long int block_samples() const {return block_size;}
	long int carry_samples() const {return carry_size;}
	long int channels() const {return channel_count;}
	long int emitted_blocks() const {return emitted_count;}
private:
	void compact_pending();
	void ensure_pad_statistics();
	void fill_padded_rows(float *destination, long int first_row, long int row_count);
	void store_last_complete_block(const float *block);
	void reset_pad_statistics();

	long int block_size;
	long int carry_size;
	long int channel_count;
	std::vector<float> pending;
	long int pending_offset_rows;
	long int real_count;
	long int emitted_count;
	bool stopped;
	bool final_partial_emitted;
	std::vector<float> last_complete_block;
	bool last_complete_available;
	bool pad_statistics_ready;
	std::vector<double> pad_means;
	std::vector<double> pad_deviations;
	std::mt19937 random_generator;
	std::normal_distribution<double> gaussian;
};

struct StreamMergeResult
{
	std::vector<StreamCandidate> publish;
	std::vector<StreamCandidate> hold;
	std::vector<StreamCandidate> discard;
};

/** Compare two candidate sets across a block boundary.
 *
 * The duplicate distance is the existing DBSCAN metric in
 * (smearing_delay/2, time), with a time allowance for the boxcar extent.
 * publish contains surviving held candidates, hold contains surviving current
 * candidates, and discard contains all suppressed candidates.
 */
StreamMergeResult merge_stream_candidates(const std::vector<StreamCandidate> &held,
	const std::vector<StreamCandidate> &current, double radius_smearing);

/** Per-channel mean and standard deviation for padded block generation. */
void compute_streaming_pad_statistics(const float *data, long int rows, long int channels,
	std::vector<double> &means, std::vector<double> &deviations);

/** Fill rows with deterministic Gaussian noise from one shared random stream. */
void fill_streaming_padded_rows(float *data, long int rows, long int channels,
	const std::vector<double> &means, const std::vector<double> &deviations,
	std::mt19937 &generator, std::normal_distribution<double> &gaussian);

#endif /* STREAMING_BLOCKS_H_ */
