/*
 * Export the full-resolution candidate arrays used by the standing FETCH
 * classifier: a 256-trial DM-time array and the native-channel time-frequency
 * array at the candidate DM.  The arrays are written before normalisation so
 * that FETCH applies the same median/std normalisation as before.
 *
 * The filterbank data window is addressed directly from the raw file; no
 * intermediate filterbank object or HDF5 write is required.  This program is
 * the TransientX-side implementation of the candidate DM transform.  It is
 * self-contained because the TransientX build does not require libhdf5.
 */

#include <omp.h>

#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <string>
#include <vector>

namespace {

constexpr int kTimeBins = 256;
constexpr int kChannelBlock = 512;
constexpr double kDispersionConstant = 4148808.0;

struct ExportHeader {
    char magic[8];
    int32_t channel_count;
    int32_t factor;
    int32_t sample_count;
    int32_t start_native;
    double dm;
    double tsamp;
    double first_frequency;
    double frequency_step;
    int64_t start_sample;
};
static_assert(sizeof(ExportHeader) == 64, "unexpected export header size");

struct Arguments {
    std::string beam_path;
    std::string output_path;
    long long nstart = 0;
    long long nsamp = 0;
    int nchans = 0;
    int nbits = 0;
    int nifs = 0;
    long long header_size = 0;
    double tsamp = 0.0;
    double fch1 = 0.0;
    double foff = 0.0;
    double dm = 0.0;
    int factor = 0;
    int start_native = 0;
    int threads = 0;
};

bool parse_arguments(int argc, char **argv, Arguments &arguments)
{
    for (int index = 1; index + 1 < argc; index += 2) {
        std::string key = argv[index];
        std::string value = argv[index + 1];
        try {
            if (key == "--beam") {
                arguments.beam_path = value;
            } else if (key == "--out") {
                arguments.output_path = value;
            } else if (key == "--nstart") {
                arguments.nstart = std::stoll(value);
            } else if (key == "--nsamp") {
                arguments.nsamp = std::stoll(value);
            } else if (key == "--nchans") {
                arguments.nchans = std::stoi(value);
            } else if (key == "--nbits") {
                arguments.nbits = std::stoi(value);
            } else if (key == "--nifs") {
                arguments.nifs = std::stoi(value);
            } else if (key == "--header-size") {
                arguments.header_size = std::stoll(value);
            } else if (key == "--tsamp") {
                arguments.tsamp = std::stod(value);
            } else if (key == "--fch1") {
                arguments.fch1 = std::stod(value);
            } else if (key == "--foff") {
                arguments.foff = std::stod(value);
            } else if (key == "--dm") {
                arguments.dm = std::stod(value);
            } else if (key == "--factor") {
                arguments.factor = std::stoi(value);
            } else if (key == "--start-native") {
                arguments.start_native = std::stoi(value);
            } else if (key == "--threads") {
                arguments.threads = std::stoi(value);
            } else {
                std::fprintf(stderr, "unknown argument: %s\n", key.c_str());
                return false;
            }
        } catch (const std::exception &) {
            std::fprintf(stderr, "invalid value for %s: %s\n",
                         key.c_str(), value.c_str());
            return false;
        }
    }
    if (arguments.beam_path.empty() || arguments.output_path.empty()
        || arguments.nchans <= 0 || arguments.nsamp <= 0
        || arguments.nbits != 8 || arguments.nifs != 1
        || arguments.factor <= 0 || arguments.factor > arguments.nsamp
        || arguments.start_native < 0
        || arguments.start_native >= arguments.nsamp
        || arguments.nstart < 0 || arguments.header_size < 0
        || arguments.tsamp <= 0.0 || arguments.dm <= 0.0) {
        std::fprintf(stderr, "incomplete or unsupported export arguments\n");
        return false;
    }
    return true;
}

long long positive_mod(long long value, long long modulus)
{
    long long result = value % modulus;
    if (result < 0) {
        result += modulus;
    }
    return result;
}

std::vector<int32_t> delay_bins(const Arguments &arguments,
                                const std::vector<double> &frequencies)
{
    std::vector<int32_t> bins(arguments.nchans);
    const double first_term = 1.0 / (frequencies[0] * frequencies[0]);
    for (int channel = 0; channel < arguments.nchans; ++channel) {
        const double inverse_frequency
            = 1.0 / (frequencies[channel] * frequencies[channel]);
        const double delay_seconds = kDispersionConstant * arguments.dm
            * (first_term - inverse_frequency) / 1000.0;
        bins[channel] = static_cast<int32_t>(
            std::nearbyint(delay_seconds / arguments.tsamp));
    }
    return bins;
}

std::vector<int32_t> candidate_delay_bins(
    const Arguments &arguments, const std::vector<double> &frequencies)
{
    std::vector<int32_t> bins(static_cast<size_t>(kTimeBins)
                              * arguments.nchans);
    const double first_term = 1.0 / (frequencies[0] * frequencies[0]);
    for (int trial = 0; trial < kTimeBins; ++trial) {
        const double candidate_dm = arguments.dm
            + (-arguments.dm + (2.0 * arguments.dm * trial) / 255.0);
        for (int channel = 0; channel < arguments.nchans; ++channel) {
            const double inverse_frequency
                = 1.0 / (frequencies[channel] * frequencies[channel]);
            const double delay_seconds = kDispersionConstant * candidate_dm
                * (first_term - inverse_frequency) / 1000.0;
            bins[static_cast<size_t>(trial) * arguments.nchans + channel]
                = static_cast<int32_t>(
                    std::nearbyint(delay_seconds / arguments.tsamp));
        }
    }
    return bins;
}

void fill_frequency_time(const Arguments &arguments, const uint8_t *data,
                         const std::vector<int32_t> &bins,
                         std::vector<float> &frequency_time)
{
    const long long sample_count = arguments.nsamp;
    const int factor = arguments.factor;
    const int channels = arguments.nchans;
#pragma omp parallel for schedule(static)
    for (int channel = 0; channel < channels; ++channel) {
        const long long delay = bins[channel];
        for (int time_bin = 0; time_bin < kTimeBins; ++time_bin) {
            const long long base
                = static_cast<long long>(arguments.start_native)
                  + static_cast<long long>(time_bin) * factor - delay;
            float total = 0.0f;
            for (int step = 0; step < factor; ++step) {
                const long long index
                    = positive_mod(base + step, sample_count);
                total += static_cast<float>(
                    data[index * channels + channel]);
            }
            frequency_time[static_cast<size_t>(time_bin) * channels
                           + channel] = total / static_cast<float>(factor);
        }
    }
}

void fill_dm_time(const Arguments &arguments, const uint8_t *data,
                  const std::vector<int32_t> &bins,
                  std::vector<float> &dm_time)
{
    const long long sample_count = arguments.nsamp;
    const int factor = arguments.factor;
    const int channels = arguments.nchans;
    std::vector<double> accumulation(
        static_cast<size_t>(kTimeBins) * kTimeBins, 0.0);
    std::vector<float> sums(static_cast<size_t>(kChannelBlock) * sample_count);

    for (int first_channel = 0; first_channel < channels;
         first_channel += kChannelBlock) {
        const int block_channels
            = std::min(kChannelBlock, channels - first_channel);
#pragma omp parallel for schedule(static)
        for (int local_channel = 0; local_channel < block_channels;
             ++local_channel) {
            const int channel = first_channel + local_channel;
            double total = 0.0;
            for (int step = 0; step < factor; ++step) {
                total += static_cast<double>(
                    data[static_cast<long long>(step) * channels + channel]);
            }
            float *channel_sums
                = sums.data()
                  + static_cast<size_t>(local_channel) * sample_count;
            for (long long index = 0; index < sample_count; ++index) {
                channel_sums[index] = static_cast<float>(total);
                long long next_index = index + factor;
                if (next_index >= sample_count) {
                    next_index -= sample_count;
                }
                total += static_cast<double>(
                    data[next_index * channels + channel])
                    - static_cast<double>(
                        data[index * channels + channel]);
            }
        }

        const int task_count = kTimeBins * kTimeBins;
#pragma omp parallel for schedule(static)
        for (int task = 0; task < task_count; ++task) {
            const int trial = task / kTimeBins;
            const int time_bin = task % kTimeBins;
            const long long base
                = static_cast<long long>(arguments.start_native)
                  + static_cast<long long>(time_bin) * factor;
            double total = 0.0;
            for (int local_channel = 0; local_channel < block_channels;
                 ++local_channel) {
                const long long delay
                    = bins[static_cast<size_t>(trial) * channels
                           + first_channel + local_channel];
                const long long index
                    = positive_mod(base - delay, sample_count);
                total += static_cast<double>(
                    sums[static_cast<size_t>(local_channel) * sample_count
                         + index]);
            }
            accumulation[static_cast<size_t>(task)] += total;
        }
    }

    for (int trial = 0; trial < kTimeBins; ++trial) {
#pragma omp parallel for schedule(static)
        for (int time_bin = 0; time_bin < kTimeBins; ++time_bin) {
            const int index = trial * kTimeBins + time_bin;
            dm_time[index] = static_cast<float>(
                accumulation[index] / static_cast<double>(factor));
        }
    }
}

}  // namespace

int main(int argc, char **argv)
{
    Arguments arguments;
    if (!parse_arguments(argc, argv, arguments)) {
        return 1;
    }
    if (arguments.threads > 0) {
        omp_set_num_threads(arguments.threads);
    }
    std::vector<double> frequencies(arguments.nchans);
    for (int channel = 0; channel < arguments.nchans; ++channel) {
        frequencies[channel] = arguments.fch1
            + arguments.foff * static_cast<double>(channel);
    }
    const std::vector<int32_t> best_bins
        = delay_bins(arguments, frequencies);
    const std::vector<int32_t> dm_bins
        = candidate_delay_bins(arguments, frequencies);

    const int file_descriptor = open(arguments.beam_path.c_str(), O_RDONLY);
    if (file_descriptor < 0) {
        std::perror("open");
        return 1;
    }
    struct stat status;
    if (fstat(file_descriptor, &status) != 0) {
        std::perror("fstat");
        close(file_descriptor);
        return 1;
    }
    const long long file_size = static_cast<long long>(status.st_size);
    const long long sample_bytes
        = static_cast<long long>(arguments.nchans) * arguments.nifs;
    if (arguments.header_size + arguments.nstart * sample_bytes
            + arguments.nsamp * sample_bytes > file_size) {
        std::fprintf(stderr, "requested data window exceeds the beam file\n");
        close(file_descriptor);
        return 1;
    }
    void *mapping = mmap(nullptr, static_cast<size_t>(file_size),
                         PROT_READ, MAP_PRIVATE, file_descriptor, 0);
    if (mapping == MAP_FAILED) {
        std::perror("mmap");
        close(file_descriptor);
        return 1;
    }
    const uint8_t *data
        = static_cast<const uint8_t *>(mapping)
          + arguments.header_size + arguments.nstart * sample_bytes;

    std::vector<float> frequency_time(
        static_cast<size_t>(kTimeBins) * arguments.nchans);
    std::vector<float> dm_time(
        static_cast<size_t>(kTimeBins) * kTimeBins);
    fill_frequency_time(arguments, data, best_bins, frequency_time);
    fill_dm_time(arguments, data, dm_bins, dm_time);

    ExportHeader header{};
    std::memcpy(header.magic, "TXDMR001", 8);
    header.channel_count = arguments.nchans;
    header.factor = arguments.factor;
    header.sample_count = static_cast<int32_t>(arguments.nsamp);
    header.start_native = arguments.start_native;
    header.dm = arguments.dm;
    header.tsamp = arguments.tsamp;
    header.first_frequency = arguments.fch1;
    header.frequency_step = arguments.foff;
    header.start_sample = arguments.nstart;

    FILE *output = std::fopen(arguments.output_path.c_str(), "wb");
    if (output == nullptr) {
        std::perror("fopen");
        munmap(mapping, static_cast<size_t>(file_size));
        close(file_descriptor);
        return 1;
    }
    const bool header_written
        = std::fwrite(&header, sizeof(header), 1, output) == 1;
    const bool frequency_written
        = std::fwrite(frequency_time.data(), sizeof(float),
                      frequency_time.size(), output)
          == frequency_time.size();
    const bool dm_written
        = std::fwrite(dm_time.data(), sizeof(float),
                      dm_time.size(), output)
          == dm_time.size();
    const bool close_success = std::fclose(output) == 0;
    munmap(mapping, static_cast<size_t>(file_size));
    close(file_descriptor);
    if (!header_written || !frequency_written || !dm_written
        || !close_success) {
        std::fprintf(stderr, "could not write export file\n");
        return 1;
    }
    return 0;
}
