/*
 * dedisperse.cpp
 *
 *  Created on: Apr 24, 2020
 *      Author: ypmen
 */

#define EIGHTBIT 1
#define NSBLK 65536

#include <iostream>
#include <cmath>
#include <vector>
#include <utility>
#include <iomanip>
#include <boost/program_options.hpp>
#include <random>
#include <unistd.h>

#include "dedisperse.h"
#include "psrfits.h"
#include "integration.h"
#include "mjd.h"
#include "databuffer.h"
#include "singlepulse.h"
#include "patch.h"
#include "preprocesslite.h"
#include "psrfitsreader.h"
#include "filterbankreader.h"
#include "streaming_filterbank_reader.h"
#include "logging.h"

using namespace std;
using namespace boost::program_options;

unsigned int num_threads;
unsigned int dbscan_radius;
unsigned int dbscan_k;

int main(int argc, const char *argv[])
{
	init_logging();

	/* options */
	int verbose = 0;

	options_description desc{"Options"};
	desc.add_options()
			("help,h", "Help")
			("verbose,v", "Print debug information")
			("threads,t", value<unsigned int>()->default_value(1), "Number of threads")
			("jump,j", value<vector<double>>()->multitoken()->default_value(vector<double>{0, 0}, "0, 0"), "Time jump at the beginning and end (s)")
			("td", value<int>()->default_value(1), "Time downsample for preprocessing")
			("fd", value<int>()->default_value(1), "Frequency downsample for preprocessing")
			("zapthre", value<float>()->default_value(4), "Threshold in IQR for zapping channels")
			("dms", value<double>()->default_value(0), "DM start")
			("ddm", value<double>()->default_value(1), "DM step")
			("ndm", value<int>()->default_value(200), "Number of DM")
			("overlap", value<double>()->default_value(0), "Overlap ratio")
			("ddplan", value<string>(), "Input ddplan file")
			("thre", value<float>()->default_value(7), "S/N threshold")
			("minw", value<float>()->default_value(1e-4), "Minimum pulse width (s)")
			("maxw", value<float>()->default_value(0.02), "Maximum pulse width (s)")
			("snrloss", value<float>()->default_value(1e-1), "S/N loss")
			("seglen,l", value<float>()->default_value(1), "Time length per segment (s)")
			("ra", value<string>()->default_value("00:00:00"), "RA (hh:mm:ss.s)")
			("dec", value<string>()->default_value("00:00:00"), "DEC (dd:mm:ss.s)")
			("ibeam,i", value<int>()->default_value(1), "Beam number")
			("telescope", value<string>()->default_value("Fake"), "Telescope name")
			("incoherent", "The beam is incoherent (ifbf). Coherent beam by default (cfbf)")
			("radius,r", value<double>()->default_value(1), "DBSCAN radius (ms)")
			("neighbors,k", value<unsigned int>()->default_value(2), "DBSCAN k")
			("maxncand", value<int>()->default_value(100), "Maximum number of candidates in one data block")
			("minpts", value<int>()->default_value(5), "Minimum points in one cluster")
			("baseline", value<vector<float>>()->multitoken()->default_value(vector<float>{0.0, 0.1}, "0.0, 0.1"), "The scale of baseline remove (s)")
			("rfi,z", value<vector<string>>()->multitoken()->zero_tokens()->composing(), "RFI mitigation [[mask tdRFI fdRFI] [kadaneF tdRFI fdRFI] [kadaneT tdRFI fdRFI] [zap fl fh] [zapchan zapfile] [zdot] [zero]]")
			("bandlimit", value<double>()->default_value(10), "Band limit of RFI mask (MHz)")
			("bandlimitKT", value<double>()->default_value(10), "Band limit of RFI kadaneT (MHz)")
			("widthlimit", value<double>()->default_value(50e-3), "Width limit of RFI kadaneF (s)")
			("threMask", value<float>()->default_value(10), "S/N threshold of Mask")
			("threKadaneF", value<float>()->default_value(7), "S/N threshold of KadaneF")
			("threKadaneT", value<float>()->default_value(7), "S/N threshold of KadaneT")
			("threPatch", value<float>()->default_value(10), "IQR threshold of patch for bad data")
			("widthPatch", value<float>()->default_value(0.4), "Width threshold (s) of patch for bad data")
			("fillPatch", value<std::string>()->default_value("none"), "Fill the bad data by [none, mean, rand] in patch")
			("fill", value<string>()->default_value("mean"), "Fill the zapped samples by [mean, rand]")
			("source_name,s", value<string>()->default_value("J0000-00"), "Source name")
			("rootname,o", value<string>()->default_value("J0000-00"), "Output rootname")
			("drop", "Drop candidates with maximum search width")
			("iqr", "Calculate variance and mean based on IQR")
			("saveimage", "Save images to fits")
			("white", "Set the background color to white")
			("repeater", "Using 2D matched filter (under development)")
			("mean", value<float>()->default_value(0), "Mean of dedispersed time series")
			("std", value<float>()->default_value(3), "Standard deviation of dedispersed time series")
			("nbits", value<int>()->default_value(8), "Data type of dedispersed time series")
			("savetim", "Output dedispersed data (sigproc format by default)")
			("format", value<string>()->default_value("pulsarx"), "Output format of dedispersed data [pulsarx(default),sigproc,presto]")
			("config,c", value<std::string>(), "Config json file (This will cover all relevant configurations)")
			("wts", "Apply DAT_WTS")
			("scloffs", "Apply DAT_SCL and DAT_OFFS")
			("zero_off", "Apply ZERO_OFF")
			("cont", "Input files are contiguous")
			("psrfits", "Input psrfits format data")
			("stream", "Process one growing filterbank file continuously")
			("stream-eof-stop", "Finalize at the current end of the growing input file")
			("finite-reference", "Process one finite filterbank file with the deterministic streaming path")
			("deterministic-tail", "Alias for --finite-reference")
			("stream-stop-file", value<string>(), "Stop when this marker file exists")
			("stream-stop-marker", value<string>(), "Alias for --stream-stop-file")
			("stream-poll-ms", value<unsigned int>()->default_value(20), "Streaming input polling interval (ms)")
			("stream-max-rows", value<long int>()->default_value(0), "Maximum complete rows read per poll (0 uses one segment)")
			("input,f", value<vector<string>>()->multitoken()->composing(), "Input files");

	positional_options_description pos_desc;
	pos_desc.add("input", -1);
	command_line_parser parser{argc, argv};
	parser.options(desc).style(command_line_style::default_style | command_line_style::allow_short);
	parser.options(desc).positional(pos_desc);
	parsed_options parsed_options = parser.run();

	variables_map vm;
	store(parsed_options, vm);
	notify(vm);

	if (vm.count("help"))
	{
		std::cout << desc << '\n';
		return 0;
	}
	if (vm.count("verbose"))
	{
		verbose = 1;
	}
	if (vm.count("input") == 0)
	{
		cerr<<"Error: no input file"<<endl;
		return -1;
	}

	nlohmann::json config;
	nlohmann::json config_patch;
	nlohmann::json config_prep;

	if (vm.count("config"))
	{
		std::ifstream config_f(vm["config"].as<std::string>());
		config = nlohmann::json::parse(config_f);

		config_patch = config["patch"];
		config_prep = config["preprocesslite"];
	}

	bool contiguous = vm.count("cont");

	num_threads = vm["threads"].as<unsigned int>();

	vector<double> jump = vm["jump"].as<vector<double>>();

	vector<string> fnames = vm["input"].as<vector<string>>();

	bool finite_reference = vm.count("finite-reference") > 0 || vm.count("deterministic-tail") > 0;
	bool streaming = vm.count("stream") > 0 || finite_reference;
	if (streaming)
	{
		if (vm.count("psrfits"))
		{
			cerr<<"Error: streaming mode supports filterbank input only"<<endl;
			return -1;
		}
		if (vm.count("savetim"))
		{
			cerr<<"Error: streaming mode does not support --savetim"<<endl;
			return -1;
		}
		if (jump[0] != 0. || jump[1] != 0.)
		{
			cerr<<"Error: streaming mode does not support a nonzero jump"<<endl;
			return -1;
		}
		if (fnames.size() != 1)
		{
			cerr<<"Error: streaming mode requires exactly one input file"<<endl;
			return -1;
		}
	}

	bool apply_wts = false;
	bool apply_scloffs = false;
	bool apply_zero_off = false;

	if (vm.count("wts"))
		apply_wts = true;
	if (vm.count("scloffs"))
		apply_scloffs = true;
	if (vm.count("zero_off"))
		apply_zero_off = true;

	PSRDataReader * reader;
	StreamingStopControl stop_control;
	StreamingFilterbankReader * stream_reader = NULL;

	if (vm.count("psrfits"))
		reader= new PsrfitsReader;
	else if (streaming)
	{
		stop_control.install_signal_handlers();
		if (vm.count("stream-stop-file"))
			stop_control.set_stop_file(vm["stream-stop-file"].as<string>());
		else if (vm.count("stream-stop-marker"))
			stop_control.set_stop_file(vm["stream-stop-marker"].as<string>());

		stream_reader = new StreamingFilterbankReader;
		stream_reader->stop_control = &stop_control;
		stream_reader->stop_on_eof = vm.count("stream-eof-stop") > 0 || finite_reference;
		reader = stream_reader;
	}
	else
		reader= new FilterbankReader;

	if (!vm["ibeam"].defaulted())
		reader->beam = std::to_string(vm["ibeam"].as<int>());
	if (!vm["telescope"].defaulted())
		reader->telescope = vm["telescope"].as<std::string>();
	if (!vm["ra"].defaulted())
		reader->ra = vm["ra"].as<std::string>();
	if (!vm["dec"].defaulted())
		reader->dec = vm["dec"].as<std::string>();
	if (!vm["source_name"].defaulted())
		reader->source_name = vm["source_name"].as<std::string>();

	reader->fnames = fnames;
	reader->sumif = true;
	reader->contiguous = contiguous;
	reader->verbose = verbose;
	reader->apply_scloffs = apply_scloffs;
	reader->apply_wts = apply_wts;
	reader->apply_zero_off = apply_zero_off;
	reader->check();
	reader->read_header();

	if (streaming && !stream_reader->header_ready)
	{
		int status = stream_reader->header_error ? 1 : 0;
		delete reader;
		return status;
	}

	long double tstart = reader->start_mjd.to_day();

	string source_name = reader->source_name;
	string s_telescope = reader->telescope;
	int ibeam = reader->beam.empty() ? 0 : std::stoi(reader->beam);
	double src_raj = 0., src_dej;
	if (!reader->ra.empty())
	{
		string ra = reader->ra;
		ra.erase(remove(ra.begin(), ra.end(), ':'), ra.end());
		src_raj = stod(ra);
	}

	if (!reader->dec.empty())
	{
		string dec = reader->dec;
		dec.erase(remove(dec.begin(), dec.end(), ':'), dec.end());
		src_dej = stod(dec);
	}

	long int nchans = reader->nchans;
	double tsamp = reader->tsamp;
	int nifs = reader->nifs;
	long int ntotal = reader->nsamples;

	vector<SinglePulse> search1;
	if (vm.count("config"))
		parse_json(vm, config, search1);
	else
		parse(vm, search1);

	vector<int> tds;
	if (vm.count("config"))
	{
		for (auto sp=search1.begin(); sp!=search1.end(); ++sp)
		{
			tds.push_back((*sp).td*(long int)(config_prep["td"]));
		}
	}
	else
	{
		for (auto sp=search1.begin(); sp!=search1.end(); ++sp)
		{
			tds.push_back((*sp).td*vm["td"].as<int>());
		}
	}

	long int td_lcm = findlcm(&tds[0], tds.size());

	long int ndump = (int)(vm["seglen"].as<float>()/tsamp)/td_lcm*td_lcm;

	DataBuffer<float> databuf(ndump, nchans);
	databuf.tsamp = tsamp;
	memcpy(&databuf.frequencies[0], reader->frequencies.data(), sizeof(double)*nchans);

	Patch patch;
	if (vm.count("config"))
	{
		patch.read_config(config_patch);
	}
	else
	{
		patch.filltype = vm["fillPatch"].as<string>();
		patch.width = vm["widthPatch"].as<float>();
		patch.threshold = vm["threPatch"].as<float>();
	}
	patch.prepare(databuf);
	patch.close();

	PreprocessLite prep;
	if (vm.count("config"))
	{
		prep.read_config(config_prep);
	}
	else
	{
		prep.td = vm["td"].as<int>();
		prep.fd = vm["fd"].as<int>();
		prep.thresig = vm["zapthre"].as<float>();
		prep.filltype = vm["fill"].as<string>();
	}
	prep.prepare(databuf);

	long int nstart = 0;
	long int nend = 0;
	if (!streaming)
	{
		nstart = jump[0]/tsamp;
		nend = ntotal-jump[1]/tsamp;

		reader->skip_start = nstart;
		reader->skip_end = ntotal - nend;
		reader->skip_head();
	}

	stringstream ss_ibeam;
	if (vm.count("incoherent"))
		ss_ibeam << "ifbf" << setw(5) << setfill('0') << ibeam;
	else
		ss_ibeam << "cfbf" << setw(5) << setfill('0') << ibeam;
	string s_ibeam = ss_ibeam.str();

	long int nsearch = search1.size();
	for (long int k=0; k<nsearch; k++)
	{
		search1[k].tstart = tstart+nstart*tsamp/86400.;
		search1[k].source_name = source_name;
		search1[k].telescope = s_telescope;
		search1[k].ibeam = ibeam;
		search1[k].src_raj = src_raj;
		search1[k].src_dej = src_dej;
		search1[k].saveimage = vm.count("saveimage");
		search1[k].white = vm.count("white");

		reader->get_filterbank_template(search1[k].fildedisp);
		search1[k].fildedisp.tstart = tstart+nstart*tsamp/86400.;
		search1[k].fildedisp.ibeam = ibeam;
		search1[k].fildedisp.fch1 = prep.frequencies.front();
		search1[k].fildedisp.foff = prep.frequencies.back()-databuf.frequencies.front();
		search1[k].fildedisp.nchans = prep.frequencies.size();
		search1[k].prepare(prep);
	}

	long int stream_carry_samples = 0;
	if (streaming)
	{
		for (auto sp=search1.begin(); sp!=search1.end(); ++sp)
		{
			long int maxwn = sp->boxcar.vwn.back();
			long int wl = maxwn/2+1;
			long int wh = (maxwn-1)/2;
			long int noverlap = sp->dedisp.noverlap;
			if (wl+wh > noverlap || noverlap > sp->dedisp.ndump)
			{
				cerr<<"Error: streaming mode requires wl+wh <= noverlap <= ndump (wl="<<wl
					<<", wh="<<wh<<", noverlap="<<noverlap<<", ndump="<<sp->dedisp.ndump<<")"<<endl;
				return -1;
			}
			long int td_ratio = ndump/sp->dedisp.ndump;
			long int raw_carry = noverlap*td_ratio;
			if (raw_carry > stream_carry_samples)
				stream_carry_samples = raw_carry;
		}
	}

	if (verbose == 1)
	{
		cout<<"Maximum width = "<<setprecision(1)<<fixed<<search1[0].maxw*1000<<" (ms)"<<endl;
	}

	if (streaming)
	{
		StreamingBlockEngine engine(ndump, nchans, stream_carry_samples);
		long int stream_chunk_rows = vm["stream-max-rows"].as<long int>();
		if (stream_chunk_rows <= 0)
			stream_chunk_rows = ndump;
		std::vector<float> chunk((size_t)stream_chunk_rows*(size_t)nchans);
		std::vector<std::vector<StreamCandidate>> held(search1.size());
		long int block_serial = 0;

		auto process_block = [&](bool stop_active, double stop_time_s)
		{
			databuf.counter += ndump;
			patch.filter(databuf);
			prep.run(databuf);
			for (size_t k=0; k<search1.size(); k++)
			{
				prep.isbusy = true;
				search1[k].fileid = 1;
				search1[k].fname = fnames[0];
				search1[k].verbose = verbose;
				search1[k].run_stream(prep, block_serial, stop_active, stop_time_s);
			}
			prep.mask.clear();

			std::vector<StreamCandidate> publish_candidates;
			for (size_t k=0; k<search1.size(); k++)
			{
				std::vector<StreamCandidate> current = search1[k].candplot.take_stream_candidates();
				if (held[k].empty())
				{
					held[k] = current;
					continue;
				}
				StreamMergeResult merge = merge_stream_candidates(held[k], current, search1[k].cluster.radius_smearing);
				search1[k].candplot.discard_stream_candidates(merge.discard);
				publish_candidates.insert(publish_candidates.end(), merge.publish.begin(), merge.publish.end());
				held[k] = merge.hold;
			}
			if (!publish_candidates.empty())
				search1[0].candplot.publish_stream_candidates(publish_candidates);
			block_serial++;
		};

		unsigned int poll_us = vm["stream-poll-ms"].as<unsigned int>()*1000;
		if (poll_us == 0)
			poll_us = 1000;
		while (true)
		{
			if (stop_control.stop_requested())
				break;

			size_t rows = stream_reader->read_available(chunk.data(), (size_t)stream_chunk_rows);
			if (rows == 0)
			{
				if (stream_reader->stop_on_eof)
					break;
				usleep(poll_us);
				continue;
			}

			if (!engine.push(chunk.data(), (long int)rows))
				break;

			while (engine.has_block())
			{
				StreamBlockInfo info;
				if (!engine.next_block(databuf.buffer.data(), info))
					break;
				process_block(false, 0.);
			}
		}

		engine.stop();
		long int stream_real_samples = engine.real_samples();
		double stream_stop_time_s = (double)stream_real_samples*tsamp;
		if (stream_real_samples > 0)
		{
			while (engine.has_block())
			{
				StreamBlockInfo info;
				if (!engine.next_block(databuf.buffer.data(), info))
					break;
				process_block(true, stream_stop_time_s);
			}

			while (true)
			{
				bool reached_end = true;
				for (size_t k=0; k<search1.size(); k++)
				{
					long int maxwn = search1[k].boxcar.vwn.back();
					long int wh = (maxwn-1)/2;
					double endpoint = (search1[k].dedisp.counter-(search1[k].dedisp.offset-search1[k].dedisp.noverlap)-wh)*search1[k].boxcar.tsamp;
					if (endpoint < stream_stop_time_s)
					{
						reached_end = false;
						break;
					}
				}
				if (reached_end)
					break;

				StreamBlockInfo info;
				if (!engine.make_drain_block(databuf.buffer.data(), info))
					break;
				process_block(true, stream_stop_time_s);
			}
		}

		std::vector<StreamCandidate> final_candidates;
		for (size_t k=0; k<search1.size(); k++)
		{
			final_candidates.insert(final_candidates.end(), held[k].begin(), held[k].end());
			held[k].clear();
		}
		if (!final_candidates.empty())
			search1[0].candplot.publish_stream_candidates(final_candidates);
	}
	else
	{
		while (!reader->is_end)
		{
			long int idxn = reader->get_ifile();
			long int n = reader->get_ifile_ordered();

			if (reader->read_data(databuf, ndump) != ndump) break;

			databuf.counter += ndump;

			patch.filter(databuf);
			prep.run(databuf);
			for (auto sp=search1.begin(); sp!=search1.end(); ++sp)
			{
				prep.isbusy = true;
				(*sp).fileid = idxn+1;
				(*sp).fname = fnames[n];
				(*sp).verbose = verbose;
				(*sp).run(prep);
			}
		}

		std::random_device rd{};
		unsigned int seed = rd();
#pragma omp parallel num_threads(num_threads)
		{
			std::mt19937 gen{seed + omp_get_thread_num()};
			std::normal_distribution<> distribution{0, 1};
#pragma omp for schedule(static)
			for (long int i=0; i<(long int)prep.buffer.size(); ++i)
			{
				prep.buffer[i] = distribution(gen);
			}
		}

		for (auto sp=search1.begin(); sp!=search1.end(); ++sp)
		{
			int nleft = sp->dedisp.offset/sp->dedisp.ndump+1;
			for (long int k=0; k<nleft; k++)
			{
				prep.counter += prep.nsamples;
				prep.isbusy = true;
				sp->run(prep);
			}
		}
	}

	if (vm["format"].as<string>() == "presto")
	{
		for (auto sp=search1.begin(); sp!=search1.end(); ++sp)
		{
			(*sp).dedisp.makeinf((*sp).fildedisp);
		}
	}
	else if (vm["format"].as<string>() != "sigproc")
	{
		for (auto sp=search1.begin(); sp!=search1.end(); ++sp)
		{
			(*sp).dedisp.modifynblock();
		}
	}

	return 0;
}
