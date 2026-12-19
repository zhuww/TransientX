#ifndef STREAMCANDIDATE_H_
#define STREAMCANDIDATE_H_

#include <string>

/** Candidate held between streaming block boundaries.
 *
 * The dedispersion buffer is released after the block is processed, so the
 * fields needed for duplicate comparison and for final candidate output are
 * copied here instead of keeping a reference to the block.
 */
struct StreamCandidate
{
	long int idm;
	long int isamp;
	int wn;
	float snr;
	double mjd;
	double relative_time_s;
	double smearing_delay_s;
	double boxcar_extent_s;
	double dm;
	double width_ms;
	float fl;
	float fh;
	int id;
	int fileid;
	std::string fname;
	std::string rootname;
	std::string s_mjd;
	std::string s_date;
	std::string s_ibeam;
	std::string s_id;
	std::string temp_basename;
	bool px_saved = false;
};

#endif /* STREAMCANDIDATE_H_ */
