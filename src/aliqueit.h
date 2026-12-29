
#ifndef __aliqueit_h
#define __aliqueit_h

#include <sstream>
#include <string>
#include <utility>
#include <vector>

#pragma warning(push)
#pragma warning(disable : 4244 4800)
#include <gmpxx.h>
#pragma warning(pop)

using namespace std;

class factordb_client;
struct factordb_lookup_context {
    factordb_client *client;
    mpz_class sequence;
    int index;
    unsigned int sequence_view_digits;
};

//Directory in which Aliqueit was started.
extern string aliqueit_working_directory;
bool initialize_working_directory();

//Precalculated factoring data used by factor().
void precalc_trial_primes();
void precalc_mersenne_primes();

//Factorization helpers exposed for deterministic unit tests.
void merge_factors(vector<pair<mpz_class, int> > & factors);
int rho(mpz_class & n, vector<mpz_class> & new_factors, unsigned int c, int max_iterations);
//Runs one ECM curve per call with B1 increasing from 1.
int run_ecm_autoinc(string input_number, vector<mpz_class> & new_factors, bool loop_forever = false);
int run_gnfs(string input_number, vector<mpz_class> & new_factors);
void add_factors(mpz_class & n, vector<pair<mpz_class, int> > & factors,
        vector<mpz_class> & new_factors, bool nowarn_invalid = false);
bool factor(mpz_class n, vector<pair<mpz_class, int> > & factors,
        vector<mpz_class> & new_factors, bool clear_factors = true,
        int max_cofactor = 0, int max_ecm_level = 0,
        const factordb_lookup_context *fdb = NULL);
void sigma(vector<pair<mpz_class, int> > & factors, mpz_class & s, mpz_class & n);

//Converts an Msieve polynomial file to GGNFS format.
bool convert_poly(string infile, string poly_name);

//finds factors in a log file
int find_log_factors(string fname, string input_number, string required_on_line, string prefix, vector<mpz_class> & factors, bool save_factorless_log = true);

//finds and validates the complete factorization in a CADO-NFS log
int find_log_factors_cado(string fname, string input_number, string required_on_line, string prefix, vector<mpz_class> & factors);

//finds factors in a gmp-ecm log file and only saves the relevant parts
int find_log_factors_gmp_ecm(string fname, string input_number, string required_on_line, string prefix, vector<mpz_class> & factors);

//checks if any factor in <factors> has >= <min_digits> digits and if so prints a special little hooray msg. :D
void check_for_neat_factors(vector<mpz_class> & factors, unsigned int min_digits);


#endif //__aliqueit_h
