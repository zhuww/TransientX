#include <algorithm>
#include <cmath>
#include <cstring>
#include <unistd.h>

#include "streaming_blocks.h"

namespace
{
	volatile std::sig_atomic_t signal_stop_requested = 0;

	void stop_signal_handler(int)
	{
		signal_stop_requested = 1;
	}

	bool candidates_are_duplicates(const StreamCandidate &first, const StreamCandidate &second, double radius)
	{
		double delta_smearing = first.smearing_delay_s-second.smearing_delay_s;
		double delta_time = std::fabs(first.relative_time_s-second.relative_time_s);
		double extent = std::max(first.boxcar_extent_s, second.boxcar_extent_s);
		double excess_time = std::max(0., delta_time-extent);
		return 0.25*delta_smearing*delta_smearing+excess_time*excess_time <= radius*radius;
	}
}

void compute_streaming_pad_statistics(const float *data, long int rows, long int channels,
	std::vector<double> &means, std::vector<double> &deviations)
{
	means.assign(channels, 0.);
	deviations.assign(channels, 1.);
	if (rows < 2)
	{
		return;
	}

	for (long int i=0; i<rows; i++)
	{
		for (long int j=0; j<channels; j++)
		{
			means[j] += data[i*channels+j];
		}
	}
	for (long int j=0; j<channels; j++)
	{
		means[j] /= rows;
	}

	std::vector<double> variances(channels, 0.);
	for (long int i=0; i<rows; i++)
	{
		for (long int j=0; j<channels; j++)
		{
			double difference = data[i*channels+j]-means[j];
			variances[j] += difference*difference;
		}
	}
	for (long int j=0; j<channels; j++)
	{
		deviations[j] = std::sqrt(variances[j]/rows);
		if (deviations[j] == 0.)
		{
			means[j] = 0.;
			deviations[j] = 1.;
		}
	}
}

void fill_streaming_padded_rows(float *data, long int rows, long int channels,
	const std::vector<double> &means, const std::vector<double> &deviations,
	std::mt19937 &generator, std::normal_distribution<double> &gaussian)
{
	for (long int i=0; i<rows; i++)
	{
		for (long int j=0; j<channels; j++)
		{
			data[i*channels+j] = (float)(means[j]+deviations[j]*gaussian(generator));
		}
	}
}

StreamingStopControl::StreamingStopControl()
{
}

void StreamingStopControl::install_signal_handlers()
{
	std::signal(SIGINT, stop_signal_handler);
	std::signal(SIGTERM, stop_signal_handler);
	std::signal(SIGQUIT, stop_signal_handler);
}

void StreamingStopControl::set_stop_file(const std::string &path)
{
	stop_file = path;
}

bool StreamingStopControl::stop_requested() const
{
	if (signal_stop_requested != 0)
	{
		return true;
	}
	if (!stop_file.empty() && access(stop_file.c_str(), F_OK) == 0)
	{
		return true;
	}
	return false;
}

StreamingBlockEngine::StreamingBlockEngine(long int block_samples, long int channels, long int carry_samples)
{
	if (block_samples <= 0 || channels <= 0 || carry_samples < 0)
	{
		throw "invalid streaming block configuration";
	}
	block_size = block_samples;
	carry_size = carry_samples;
	channel_count = channels;
	pending_offset_rows = 0;
	real_count = 0;
	emitted_count = 0;
	stopped = false;
	final_partial_emitted = false;
	last_complete_available = false;
	pad_statistics_ready = false;
	pending.reserve((size_t)block_size*(size_t)channel_count);
	last_complete_block.resize((size_t)block_size*(size_t)channel_count);
	random_generator.seed(0x54585431u);
	gaussian = std::normal_distribution<double>(0., 1.);
}

bool StreamingBlockEngine::push(const float *rows, long int row_count)
{
	if (stopped)
	{
		return false;
	}
	if (row_count <= 0)
	{
		return true;
	}
	compact_pending();
	pending.insert(pending.end(), rows, rows+row_count*channel_count);
	real_count += row_count;
	return true;
}

void StreamingBlockEngine::end_of_stream()
{
	stop();
}

void StreamingBlockEngine::stop()
{
	stopped = true;
}

bool StreamingBlockEngine::has_block() const
{
	long int pending_rows = (long int)(pending.size()/channel_count)-pending_offset_rows;
	if (pending_rows >= block_size)
	{
		return true;
	}
	return stopped && !final_partial_emitted && pending_rows > 0;
}

bool StreamingBlockEngine::can_drain() const
{
	return stopped && !has_block();
}

void StreamingBlockEngine::compact_pending()
{
	long int total_rows = (long int)(pending.size()/channel_count);
	if (pending_offset_rows <= 0)
	{
		return;
	}
	if (pending_offset_rows >= total_rows)
	{
		pending.clear();
		pending_offset_rows = 0;
		return;
	}
	if (2*pending_offset_rows >= total_rows)
	{
		pending.erase(pending.begin(), pending.begin()+(size_t)pending_offset_rows*(size_t)channel_count);
		pending_offset_rows = 0;
	}
}

void StreamingBlockEngine::store_last_complete_block(const float *block)
{
	std::memcpy(last_complete_block.data(), block, sizeof(float)*(size_t)block_size*(size_t)channel_count);
	last_complete_available = true;
}

void StreamingBlockEngine::ensure_pad_statistics()
{
	if (pad_statistics_ready)
	{
		return;
	}
	if (last_complete_available)
	{
		compute_streaming_pad_statistics(last_complete_block.data(), block_size, channel_count, pad_means, pad_deviations);
	}
	else
	{
		long int rows = (long int)(pending.size()/channel_count)-pending_offset_rows;
		compute_streaming_pad_statistics(pending.data()+(size_t)pending_offset_rows*(size_t)channel_count, rows, channel_count, pad_means, pad_deviations);
	}
	pad_statistics_ready = true;
}

void StreamingBlockEngine::fill_padded_rows(float *destination, long int first_row, long int row_count)
{
	fill_streaming_padded_rows(destination+(size_t)first_row*(size_t)channel_count, row_count,
		channel_count, pad_means, pad_deviations, random_generator, gaussian);
}

bool StreamingBlockEngine::next_block(float *destination, StreamBlockInfo &info)
{
	if (!has_block())
	{
		return false;
	}

	long int pending_rows = (long int)(pending.size()/channel_count)-pending_offset_rows;
	long int block_first = emitted_count*block_size;
	const float *source = pending.data()+(size_t)pending_offset_rows*(size_t)channel_count;

	info = StreamBlockInfo();
	info.sequence = emitted_count+1;
	info.block_samples = block_size;
	info.block_first_sample = block_first;
	info.carry_first_sample = std::max((long int)0, block_first-carry_size);
	info.carry_samples = std::min(carry_size, block_first);

	if (pending_rows >= block_size)
	{
		std::memcpy(destination, source, sizeof(float)*(size_t)block_size*(size_t)channel_count);
		pending_offset_rows += block_size;
		info.primary_first_sample = block_first;
		info.primary_samples = block_size;
		info.padded = false;
		info.stop_block = false;
		info.drain_block = false;
		store_last_complete_block(destination);
		compact_pending();
	}
	else
	{
		ensure_pad_statistics();
		std::memcpy(destination, source, sizeof(float)*(size_t)pending_rows*(size_t)channel_count);
		fill_padded_rows(destination, pending_rows, block_size-pending_rows);
		info.primary_first_sample = block_first;
		info.primary_samples = pending_rows;
		info.padded = true;
		info.stop_block = true;
		info.drain_block = false;
		final_partial_emitted = true;
		pending.clear();
		pending_offset_rows = 0;
		pad_statistics_ready = true;
	}

	emitted_count++;
	return true;
}

bool StreamingBlockEngine::make_drain_block(float *destination, StreamBlockInfo &info)
{
	if (!can_drain())
	{
		return false;
	}
	ensure_pad_statistics();
	fill_padded_rows(destination, 0, block_size);

	long int block_first = emitted_count*block_size;
	info = StreamBlockInfo();
	info.sequence = emitted_count+1;
	info.block_first_sample = block_first;
	info.primary_first_sample = block_first;
	info.primary_samples = 0;
	info.carry_first_sample = std::max((long int)0, real_count-carry_size);
	info.carry_samples = std::min(carry_size, real_count);
	info.block_samples = block_size;
	info.padded = true;
	info.stop_block = false;
	info.drain_block = true;
	emitted_count++;
	return true;
}

StreamMergeResult merge_stream_candidates(const std::vector<StreamCandidate> &held,
	const std::vector<StreamCandidate> &current, double radius_smearing)
{
	std::vector<char> drop_held(held.size(), 0);
	std::vector<char> drop_current(current.size(), 0);

	for (size_t i=0; i<held.size(); i++)
	{
		for (size_t j=0; j<current.size(); j++)
		{
			if (!candidates_are_duplicates(held[i], current[j], radius_smearing))
			{
				continue;
			}

			bool keep_held = false;
			if (held[i].snr > current[j].snr)
			{
				keep_held = true;
			}
			else if (held[i].snr < current[j].snr)
			{
				keep_held = false;
			}
			else if (held[i].relative_time_s < current[j].relative_time_s)
			{
				keep_held = true;
			}
			else if (held[i].relative_time_s > current[j].relative_time_s)
			{
				keep_held = false;
			}
			else
			{
				keep_held = true;
			}

			if (keep_held)
			{
				drop_current[j] = 1;
			}
			else
			{
				drop_held[i] = 1;
			}
		}
	}

	StreamMergeResult result;
	for (size_t i=0; i<held.size(); i++)
	{
		if (drop_held[i])
		{
			result.discard.push_back(held[i]);
		}
		else
		{
			result.publish.push_back(held[i]);
		}
	}
	for (size_t j=0; j<current.size(); j++)
	{
		if (drop_current[j])
		{
			result.discard.push_back(current[j]);
		}
		else
		{
			result.hold.push_back(current[j]);
		}
	}
	return result;
}
