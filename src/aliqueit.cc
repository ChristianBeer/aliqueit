
//aliqueit, computes aliquot sequences
//Mikael Klasson 2009-2011
//mklasson at googles big mail thing
//http://mklasson.com
//
//Additional code by Greebley, bsquared, and bchaffin.
//Christian Beer 2015-2018 with permission from mklasson

#include <vector>
#include <map>
#include <set>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <cstring>
#include <cerrno>
#include <cstdio>
#include <stdlib.h>
#include <ctype.h>
#include <math.h>
#include <sys/stat.h>
#ifdef _WIN32
#include <direct.h>
#include <io.h>
#else
#include <dirent.h>
#endif
#ifndef _WIN32
#include <csignal>
#include <sys/types.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>
#endif
#include "cfg.h"
#include "misc.h"
#include "aliqueit.h"
#include "aliqueit_cli.h"
#include "sequence_state.h"
#include "factordb.h"

#pragma warning(push)
#pragma warning(disable : 4244 4800)
#include <gmpxx.h>
#pragma warning(pop)

using namespace std;

#ifndef _WIN32
// Coordinates safe interruption and shutdown of external commands.
namespace {

volatile sig_atomic_t interrupt_requested = 0;

void handle_interrupt(int) {
    interrupt_requested = 1;
}

void process_error(const char *operation) {
    int error = errno;
    cerr << "ERROR: " << operation << ": " << strerror(error) << endl;
    exit(1);
}

// Exit at safe points, outside the signal handler.
void check_interrupt() {
    if (interrupt_requested) {
        cerr << "\nInterrupted; stopping." << endl;
        exit(130);
    }
}

int pending_interrupt() {
    if (interrupt_requested) return 1;
    sigset_t pending;
    if (sigpending(&pending) == -1) return -1;
    return sigismember(&pending, SIGINT);
}

void install_interrupt_handler() {
    struct sigaction action = {};
    action.sa_handler = handle_interrupt;
    sigemptyset(&action.sa_mask);
    if (sigaction(SIGINT, &action, NULL) == -1) process_error("install SIGINT handler");
    action.sa_handler = SIG_DFL;
    if (sigaction(SIGCHLD, &action, NULL) == -1) process_error("restore SIGCHLD disposition");
    sigset_t unblocked;
    sigemptyset(&unblocked);
    sigaddset(&unblocked, SIGINT);
    if (sigprocmask(SIG_UNBLOCK, &unblocked, NULL) == -1) process_error("unblock SIGINT");
}

bool signal_group(pid_t group, int signal_number) {
    if (kill(-group, signal_number) == -1 && errno != ESRCH) {
        int error = errno;
        cerr << "ERROR: cannot signal process group " << group << ": "
             << strerror(error) << endl;
        return false;
    }
    return true;
}

void wait_for_grace_period(long seconds) {
    struct timespec remaining = {seconds, 0};
    while (nanosleep(&remaining, &remaining) == -1) {
        if (errno != EINTR) {
            cerr << "ERROR: cannot wait for process shutdown: " << strerror(errno) << endl;
            return;
        }
    }
}

void stop_group(pid_t child) {
    // Keep the shell unreaped during escalation so its process-group ID cannot be reused.
    signal_group(child, SIGINT);
    wait_for_grace_period(2);
    signal_group(child, SIGTERM);
    wait_for_grace_period(1);
    bool killed = signal_group(child, SIGKILL);
    for (int attempts = 0; attempts < 100; ++attempts) {
        pid_t result = waitpid(child, NULL, WNOHANG);
        if (result == child || (result == -1 && errno == ECHILD)) return;
        if (result == -1 && errno != EINTR) {
            cerr << "ERROR: cannot reap interrupted command: " << strerror(errno) << endl;
            return;
        }
        if (!killed) break;
        struct timespec pause = {0, 10000000};
        if (nanosleep(&pause, NULL) == -1 && errno != EINTR) {
            cerr << "ERROR: cannot wait for interrupted command: " << strerror(errno) << endl;
            break;
        }
    }
    cerr << "ERROR: interrupted command did not exit after SIGKILL" << endl;
}

void command_error(pid_t child, const char *operation) {
    int error = errno;
    stop_group(child);
    errno = error;
    process_error(operation);
}

int run_command(const string &command) {
    check_interrupt();
    sigset_t blocked, previous;
    sigemptyset(&blocked);
    sigaddset(&blocked, SIGINT);
    if (sigprocmask(SIG_BLOCK, &blocked, &previous) == -1) process_error("block SIGINT");
    int pending = pending_interrupt();
    if (pending == -1) process_error("check pending SIGINT");
    if (pending) {
        interrupt_requested = 1;
        check_interrupt();
    }

    pid_t child = fork();
    if (child == -1) process_error("fork external command");
    if (child == 0) {
        if (setpgid(0, 0) == -1) {
            const char message[] = "ERROR: cannot create child process group\n";
            write(STDERR_FILENO, message, sizeof(message) - 1);
            _exit(127);
        }
        struct sigaction action = {};
        action.sa_handler = SIG_DFL;
        sigemptyset(&action.sa_mask);
        if (sigaction(SIGINT, &action, NULL) == -1 ||
                sigprocmask(SIG_SETMASK, &previous, NULL) == -1) {
            const char message[] = "ERROR: cannot restore child signal state\n";
            write(STDERR_FILENO, message, sizeof(message) - 1);
            _exit(127);
        }
        execl("/bin/sh", "sh", "-c", command.c_str(), static_cast<char *>(NULL));
        const char message[] = "ERROR: cannot execute /bin/sh\n";
        write(STDERR_FILENO, message, sizeof(message) - 1);
        _exit(127);
    }
    if (setpgid(child, child) == -1) {
        int error = errno;
        if (getpgid(child) != child) {
            kill(child, SIGKILL);
            while (waitpid(child, NULL, 0) == -1 && errno == EINTR) {}
            errno = error;
            process_error("create child process group");
        }
    }
    if (sigprocmask(SIG_SETMASK, &previous, NULL) == -1)
        command_error(child, "restore signal mask");

    for (;;) {
        if (interrupt_requested) {
            stop_group(child);
            check_interrupt();
        }

        siginfo_t info = {};
        if (waitid(P_PID, child, &info, WEXITED | WNOHANG | WNOWAIT) == -1) {
            if (errno == EINTR) continue;
            if (errno == ECHILD) process_error("wait for external command");
            command_error(child, "wait for external command");
        }
        if (info.si_pid == child) {
            if (sigprocmask(SIG_BLOCK, &blocked, &previous) == -1)
                command_error(child, "block SIGINT while reaping command");
            pending = pending_interrupt();
            if (pending == -1) command_error(child, "check pending SIGINT");
            if (pending) {
                interrupt_requested = 1;
                stop_group(child);
                check_interrupt();
            }
            int status;
            while (waitpid(child, &status, 0) == -1) {
                if (errno != EINTR) process_error("reap external command");
            }
            if (sigprocmask(SIG_SETMASK, &previous, NULL) == -1) process_error("restore signal mask");
            check_interrupt();
            return status;
        }
        struct timespec pause = {0, 10000000};
        if (nanosleep(&pause, NULL) == -1 && errno != EINTR)
            command_error(child, "wait for external command");
    }
}

} // namespace
#else
namespace {
void check_interrupt() {}
void install_interrupt_handler() {}
int run_command(const string &command) { return system(command.c_str()); }
}
#endif

const string version = "v1.13";

string aliqueit_working_directory;

bool initialize_working_directory() {
    aliqueit_working_directory.clear();
    vector<char> cwd(256);
    for (;;) {
#ifdef _WIN32
        char *result = _getcwd(&cwd[0], static_cast<int>(cwd.size()));
#else
        char *result = getcwd(&cwd[0], cwd.size());
#endif
        if (result) {
            aliqueit_working_directory = result;
            return true;
        }
        if (errno != ERANGE) {
            cerr << "ERROR: cannot determine working directory: " << strerror(errno) << endl;
            return false;
        }
        cwd.resize(cwd.size() * 2);
    }
}


vector<unsigned int> trial_primes; //precalced primes for trial factoring
vector<pair<unsigned int, mpz_class> > mersenne_primes; //storage for pre calculated mersenne primes

map<mpz_class, unsigned int> seq_values; //seq_value -> index. cached sequence values. Used to detect cycles

bool skip_ecm = false; //cmdline arg "-e" skips ecm on the current sequence iteration
bool use_yafu_factor = false; //cmdline arg "-y" uses yafu for everything after initial testing with trial division and rho

//checks if <value> restarts a cycle.
//if it does, the cycle is printed and the program exits. otherwise the value is added for future cycle detection.

void add_and_check_cycle(unsigned int index, mpz_class & value) {
    check_interrupt();
    if (seq_values.count(value)) {
        log_and_print("Cycle detected: index " + tostring(seq_values[value]) + " to " + tostring(index - 1) + ".\n");
        exit(0);
    }
    seq_values[value] = index;
}

//checks if <value> < <seq>, i.e. the sequence merges with an earlier sequence number.

void check_merge(mpz_class & seq, mpz_class & value, int index) {
    check_interrupt();
    if (cfg.detect_merge && value < seq) {
        log_and_print("Sequence merges with earlier sequence " + value.get_str() + " at index " + tostring(index) + ".\n");
        exit(0);
    }
}

void precalc_trial_primes() {
    cout << "Precalcing primes for trial factoring..." << endl;
    mpz_class p(2);
    while (p < cfg.trial_cutoff) {
        check_interrupt();
        trial_primes.push_back(p.get_ui());
        mpz_nextprime(p.get_mpz_t(), p.get_mpz_t());
    }
}

void add_mersenne_prime(unsigned int p) {
    mpz_class mp(0);
    mpz_ui_pow_ui(mp.get_mpz_t(), 2, p);
    mp--;
    mersenne_primes.push_back(make_pair(p, mp));
}

void precalc_mersenne_primes() {
    cout << "Preloading mersenne primes for trial factoring..." << endl;
    // no primality testing is done to those, make sure those are prime before adding here
    add_mersenne_prime(13);
    add_mersenne_prime(17);
    add_mersenne_prime(19);
    add_mersenne_prime(31);
    add_mersenne_prime(61);
    add_mersenne_prime(89);
    add_mersenne_prime(107);
    add_mersenne_prime(127);
    // driver/guide detection will only use the first 8 but factor() will use all
}

//sorts factors and merges any <p,x>,<p,y> into <p,x+y>

void merge_factors(vector<pair<mpz_class, int> > & factors) {
    sort(factors.begin(), factors.end());
    for (size_t j = 1; j < factors.size();) {
        if (factors[j].first == factors[j - 1].first) {
            factors[j - 1].second += factors[j].second;
            factors.erase(factors.begin() + j);
        } else {
            ++j;
        }
    }
}

//finds factors in a log file

int find_log_factors(string fname, string input_number, string required_on_line, string prefix, vector<mpz_class> & factors, bool save_factorless_log) {
    string line, factor;
    int found_factors = 0;

    ifstream ftmp(fname.c_str());
    while (getline(ftmp, line)) {
        size_t pos = line.find(input_number);
        if (pos != line.npos) {
            mpz_class input(input_number, 10);
            while (getline(ftmp, line)) {
                pos = line.find(prefix);
                if (pos != line.npos && line.find(required_on_line) != line.npos) {
                    stringstream ss(line.substr(pos + prefix.size()));
                    ss >> ws >> factor;
                    mpz_class fac(factor, 10);
                    if (mpz_divisible_p(input.get_mpz_t(), fac.get_mpz_t())) {
                        factors.push_back(fac);
                        ++found_factors;
                    } else {
                        log_and_print("WARNING: bad factor found: " + factor + "\n");
                    }
                }
            }
            break;
        }
    }
    ftmp.close();
    if (cfg.save_log && (found_factors || save_factorless_log)) {
        append_file(fname, cfg.log_file);
    }
    return found_factors;
}

//finds and validates the complete factorization in a CADO-NFS log

int find_log_factors_cado(string fname, string input_number, string required_on_line, string prefix, vector<mpz_class> & factors) {
    ifstream ftmp(fname.c_str());
    if (!ftmp.is_open()) {
        log_and_print("ERROR: cannot open factor log: " + fname + "\n");
        return 0;
    }
    string line, factor;
    vector<mpz_class> found;
    while (getline(ftmp, line)) {
        check_interrupt();
        size_t pos = line.find(prefix);
        if (pos == string::npos || line.find(required_on_line) == string::npos) continue;
        stringstream values(line.substr(pos + prefix.size()));
        vector<mpz_class> candidate;
        mpz_class remaining(input_number, 10);
        bool valid = true;
        while (values >> factor) {
            if (!isnumber(factor)) {
                valid = false;
                break;
            }
            mpz_class value(factor, 10);
            if (value <= 1 || !mpz_divisible_p(remaining.get_mpz_t(), value.get_mpz_t())) {
                valid = false;
                break;
            }
            remaining /= value;
            candidate.push_back(value);
        }
        if (!valid || candidate.size() < 2 || remaining != 1) {
            log_and_print("WARNING: invalid factors in log: " + fname + "\n");
            continue;
        }
        found = candidate;
    }
    if (ftmp.bad()) {
        log_and_print("ERROR: cannot read factor log: " + fname + "\n");
        return 0;
    }
    ftmp.close();
    if (cfg.save_log) append_file(fname, cfg.log_file);
    factors.insert(factors.end(), found.begin(), found.end());
    return static_cast<int>(found.size());
}

//finds factors in a gmp-ecm log file and only saves the relevant parts

int find_log_factors_gmp_ecm(string fname, string input_number, string required_on_line, string prefix, vector<mpz_class> & factors) {
    string line, factor;
    int found_factors = 0;
    string save_to_log;
    int curve = 0;

    ifstream ftmp(fname.c_str());
    while (getline(ftmp, line)) {
        if (line.substr(0, 5) == "Using") {
            save_to_log = ""; //reset what we're going to log
            ++curve;
        }
        save_to_log += line + "\n";
        size_t pos = line.find(prefix);
        if (pos != line.npos && line.find(required_on_line) != line.npos) {
            stringstream ss(line.substr(pos + prefix.size()));
            ss >> ws >> factor;
            factors.push_back(mpz_class(factor, 10));
            ++found_factors;
            save_to_log = "Curve " + tostring(curve) + ":\n" + save_to_log;
            log_msg(save_to_log, false);
        }
    }
    ftmp.close();
    return found_factors;
}

//checks if any factor in <factors> has >= <min_digits> digits and if so prints a special little hooray msg. :D

void check_for_neat_factors(vector<mpz_class> & factors, unsigned int min_digits) {
    for (size_t j = 0; j < factors.size(); ++j) {
        string f = factors[j].get_str();
        if (f.size() >= min_digits && mpz_probab_prime_p(factors[j].get_mpz_t(), 25)) {
            string msg = "*** Neat " + tostring(f.size()) + "-digit factor found: " + f + "\n";
            log_and_print(msg);
        }
    }
}

//returns an estimation of the appropriate factor-digit level to do ecm to for the given input size

float get_ecm_level_gnfs(unsigned int input_digits) {
    //magic formula making ecm_time/nfs_time = 1/4 fit decently for the range c100..c120 on my machine, a core i7.
    //this is equivalent to doing ecm to a factor size level of 32.9 for c100 and 37.6 for c120.
    //32.9 is interpreted to mean up to and including 30 digits plus 2.9/5 of the 35-digit level.
    //return 9.4f + 0.235f * input_digits;
    return cfg.gnfs_k * input_digits + cfg.gnfs_m;
}

//returns an estimation of the appropriate factor-digit level to do ecm to for the given input size

float get_ecm_level_qs(unsigned int input_digits) {
    //magic formula making ecm_time/qs_time = 1/4 fit decently for the range c70..c95 on my machine, a core i7..
    //this is equivalent to doing ecm to a factor size level of 20.1 for c70 and 31.3 for c95.
    //return 0.448f * input_digits - 11.26f;
    return cfg.qs_k * input_digits + cfg.qs_m;
}

//returns an estimation of the appropriate factor-digit level to do ecm to for the given input size
//calls the appropriate *_qs or *_gnfs

float get_ecm_level(unsigned int input_digits) {
    if (input_digits < cfg.gnfs_cutoff) {
        return get_ecm_level_qs(input_digits);
    } else {
        return get_ecm_level_gnfs(input_digits);
    }
}

//run ecm on big input_numbers using ~ gmp-ecm recommended settings and trying to make the ecm time take a constant fraction of the qs/gnfs time.

int run_ecm_big(string input_number, vector<mpz_class> & new_factors, int max_ecm_level) {
    int ecm_settings[][3] = {
        { 20, 24400, 41},
        { 25, 77000, 119},
        { 30, 445000, 339},
        { 35, 1305000, 818},
        { 40, 4580000, 1507},
        { 45, 22020000, 1826},
        { 50, 46920000, 8177},
        { 55, 153320000, 12017},
        { 60, 496040000, 17798},
        { 65, 1328410000, 49784}, //quick, someone find a way for this to be useful!
    };
    float max_factor_size = get_ecm_level((unsigned int) input_number.size());

    int prev_level_digits = 0;
    bool done = false;
    for (int level = 0; !done && level < sizeof ( ecm_settings) / (3 * sizeof ( int)); ++level) {
        int b1 = ecm_settings[level][1];
        int curves = ecm_settings[level][2];
        //Added for the -m option to exit ecm early
        if (max_ecm_level > 0 && level >= max_ecm_level) {
            break;
        }
        if (max_factor_size < ecm_settings[level][0]) {
            curves = (int) (curves * (max_factor_size - prev_level_digits) / (ecm_settings[level][0] - prev_level_digits));
            if (!curves) break; //if curves is 0 we'll ecm forever (or until we find a factor, whichever comes first)
            done = true;
        }

        //P-1
        int pb1 = (int) (b1 * 10 * cfg.b1scale_pm1);
        string msg = "c" + tostring(input_number.size()) + ": running P-1 at B1=" + scientify(pb1) + "...";
        log_msg("\n", false);
        log_msg(msg + "\n");
        cout << msg << "              \r" << flush;
        run_command("echo " + input_number + " | " + cfg.ecm_cmd + " -pm1 "
                + tostring(pb1) + " > " + cfg.ecm_tempfile);
        int num_facs = find_log_factors_gmp_ecm(cfg.ecm_tempfile, input_number, "Factor found", ": ", new_factors);
        if (num_facs) {
            check_for_neat_factors(new_factors, cfg.neat_factor_limit_pm1);
            return num_facs;
        }

        //P+1
        pb1 = (int) (b1 * 5 * cfg.b1scale_pp1);
        msg = "c" + tostring(input_number.size()) + ": running P+1 x3 at B1=" + scientify(pb1) + "...";
        log_msg("\n", false);
        log_msg(msg + "\n");
        cout << msg << "              \r" << flush;
        run_command("echo " + input_number + " | " + cfg.ecm_cmd + " -one -pp1 -c 3 "
                + tostring(pb1) + " > " + cfg.ecm_tempfile);
        num_facs = find_log_factors_gmp_ecm(cfg.ecm_tempfile, input_number, "Factor found", ": ", new_factors);
        if (num_facs) {
            check_for_neat_factors(new_factors, cfg.neat_factor_limit_pp1);
            return num_facs;
        }

        //ECM
        b1 = (int) (b1 * cfg.b1scale_ecm);
        msg = "c" + tostring(input_number.size()) + ": running " + tostring(curves) + " ecm curves at B1=" + scientify(b1) + "...";
        log_msg("\n", false);
        log_msg(msg + "\n");
        cout << msg << "              \r" << flush;
        if (cfg.use_ecmpy) { //use ecm.py for multithreading
            run_command("echo " + input_number + " | " + cfg.ecmpy_cmd + " -one -c " + tostring(curves)
                    + " -out " + cfg.ecm_tempfile + " " + tostring(b1));
        } else { //use regular ecm
            run_command("echo " + input_number + " | " + cfg.ecm_cmd + " -one -c " + tostring(curves)
                    + " " + tostring(b1) + " > " + cfg.ecm_tempfile);
        }
        num_facs = find_log_factors_gmp_ecm(cfg.ecm_tempfile, input_number, "Factor found", ": ", new_factors);
        if (num_facs) {
            check_for_neat_factors(new_factors, cfg.neat_factor_limit_ecm);
            return num_facs;
        }

        prev_level_digits = ecm_settings[level][0];
    }
    return 0;
}

//run auto-increasing ecm using #curves decided by <ecm_depth> or infinitely many if <loop_forever> is true

int run_ecm_autoinc(string input_number, vector<mpz_class> & new_factors, bool loop_forever) {
    delete_file(cfg.ecm_tempfile);

    //find #curves to run
    size_t input_digits = input_number.size();
    size_t digits = 0, curves = 0;
    if (!loop_forever) {
        string line;
        stringstream ss(cfg.ecm_depth);
        while (ss >> digits) {
            if (digits > input_digits) break;
            getline(ss, line, ',');
            curves = atoi(line.c_str());
        }

        if (!curves) return 0;
    }

    string msg = "c" + tostring(input_digits) + ": running " + (loop_forever ? string("auto-increasing ecm curves...")
                    : tostring(curves) + " auto-increasing ecm curves...");
    log_msg("\n", false);
    log_msg(msg + "\n");
    cout << msg << "                 \r" << flush;

    double cur_B1 = 1000.0;
    for (size_t curve = 0; loop_forever || curve < curves; ++curve) {
        string b1 = tostring(static_cast<unsigned long long>(cur_B1));
        run_command("echo " + input_number + " | " + cfg.ecm_cmd + " -one -c 1 " + b1 + " >> " + cfg.ecm_tempfile);

        int num_facs = find_log_factors_gmp_ecm(cfg.ecm_tempfile, input_number, "Factor found", ": ", new_factors);
        if (num_facs) {
            check_for_neat_factors(new_factors, cfg.neat_factor_limit_ecm);
            return num_facs;
        }

        //Emulate the former -I 1 progression: round(B1 + 1 * sqrt(B1)).
        cur_B1 = round(cur_B1 + 1.0 * sqrt(cur_B1));
    }
    return 0;
}

int run_ecm(string input_number, vector<mpz_class> & new_factors, int max_ecm_level) {
    if (input_number.size() < cfg.big_ecm_cutoff) {
        return run_ecm_autoinc(input_number, new_factors);
    } else {
        return run_ecm_big(input_number, new_factors, max_ecm_level);
    }
}

//do at most <max_iterations> steps of Pollard's rho algorithm using f(x)=x^2+<c> (mod <n>)
//returns #factors found (if <new_factors> was empty)

int rho(mpz_class & n, vector<mpz_class> & new_factors, unsigned int c, int max_iterations) {
    mpz_t x, y, d, t;
    mpz_init_set_ui(x, 2);
    mpz_init_set_ui(y, 2);
    mpz_init_set_ui(d, 1);
    mpz_init_set_ui(t, 1);
    mpz_ptr pn = n.get_mpz_t();
    unsigned int pow = 1, lam = 1;
    for (int j = 1; j <= max_iterations; ++j) {
        if (j % 100 == 0) check_interrupt();
        //Floyd's cycle finder
        //mpz_powm_ui( x, x, 2, pn );
        //mpz_add_ui( x, x, c );
        //mpz_powm_ui( y, y, 2, pn );
        //mpz_add_ui( y, y, c );
        //mpz_powm_ui( y, y, 2, pn );
        //mpz_add_ui( y, y, c );
        //mpz_sub( d, x, y );
        //mpz_abs( d, d );

        //Brent's cycle finder
        if (pow == lam) {
            mpz_set(x, y);
            pow *= 2;
            lam = 0;
        }
        ++lam;
        mpz_powm_ui(y, y, 2, pn);
        mpz_add_ui(y, y, c);
        mpz_sub(d, x, y);
        mpz_abs(d, d);

        //gcd phase
        mpz_mul(t, t, d);
        mpz_mod(t, t, pn);
        if (j % 100 == 0 || j == max_iterations) {
            mpz_gcd(t, t, pn);
            if (mpz_cmp_ui(t, 1)) {
                if (mpz_cmp(t, pn)) {
                    new_factors.push_back(mpz_class(t));
                }
                break;
            }
        }
    }
    mpz_clear(x);
    mpz_clear(y);
    mpz_clear(d);
    mpz_clear(t);
    return (int) new_factors.size();
}

//returns #factors found (only finds max 1 factor 1 now)

int run_rho(mpz_class & input_number, vector<mpz_class> & new_factors) {
    log_msg("\n", false);
    log_msg("c" + tostring(input_number.get_str().size()) + ": running rho...\n");

    //use yafu's rho
    //delete_file( "factor.log" );
    //system( ( yafu_cmd + " \"rho(" + input_number + ")\" > " + null_device ).c_str() );
    //return find_log_factors( "factor.log", input_number, ": found ", " = ", new_factors );

    //use internal rho for significant speed increase on small numbers (no log parsing etc)
    if (rho(input_number, new_factors, 1, 15000)) {
        return 1;
    }
    //if( rho( input_number, new_factors, 3, 6000 ) ) {
    //	return 1;
    //}
    //if( rho( input_number, new_factors, 2, 6000 ) ) {
    //	return 1;
    //}
    return 0;
}

//returns #factors found

int run_yafu_siqs(string input_number, vector<mpz_class> & new_factors) {
    delete_file("factor.log"); //remove old log...

    string hide_output = "";
    if (input_number.size() < cfg.hide_output_limit) {
        hide_output = " > " + cfg.null_device; //avoid spamming the screen when factorisation just takes a couple of seconds
        cout << "c" << input_number.size() << ": running qs (yafu)...                                         \r" << flush;
    }

    log_msg("\n", false);
    log_and_print("c" + tostring(input_number.size()) + ": running qs (yafu)...\n");

    run_command(cfg.yafu_cmd + " \"siqs(" + input_number + ")\"" + hide_output);

    int num_found = find_log_factors("factor.log", input_number, " prp", " = ", new_factors);
    if (!num_found) {
        cout << "WARNING: couldn't find factor in factor.log" << endl;
    }
    return num_found;
}

//returns #factors found

int run_yafu_factor(string input_number, vector<mpz_class> & new_factors, bool no_ecm, bool pretest_only) {
    delete_file("factor.log"); //remove old log...

    string hide_output = "";
    if (input_number.size() < cfg.hide_output_limit) {
        hide_output = " > " + cfg.null_device; //avoid spamming the screen when factorisation just takes a couple of seconds
        cout << "c" << input_number.size() << ": running factor (yafu)...                                         \r" << flush;
    }

    log_msg("\n", false);
    log_and_print("c" + tostring(input_number.size()) + ": running factor (yafu)...\n");

    string pretest_arg = pretest_only ? " -pretest " : "";
    string noecm_arg = no_ecm ? " -noecm " : "";

    run_command(cfg.yafu_cmd + " \"factor(" + input_number + ")\"" + pretest_arg + noecm_arg + hide_output);

    int num_found = find_log_factors("factor.log", input_number, " prp", " = ", new_factors);
    if (!num_found && !pretest_only) {
        cout << "WARNING: couldn't find factor in factor.log" << endl;
    }
    return num_found;
}


//returns #factors found

int run_msieve(string input_number, vector<mpz_class> & new_factors) {
    delete_file("msieve.log"); //remove old log...

    string hide_output = "";
    if (input_number.size() < cfg.hide_output_limit) {
        hide_output = " 2> " + cfg.null_device; //avoid spamming the screen when factorisation just takes a couple of seconds
        cout << "c" << input_number.size() << ": running qs (msieve)...                                         \r" << flush;
    }

    log_msg("\n", false);
    log_and_print("c" + tostring(input_number.size()) + ": running qs (msieve)...\n");

    run_command(cfg.msieve_cmd + " " + input_number + hide_output);
    int num_found = find_log_factors("msieve.log", input_number, "factor:", "factor:", new_factors);
    if (!num_found) {
        cout << "WARNING: couldn't find factor in msieve.log" << endl;
    }
    return num_found;
}

//run qs using yafu/msieve (or both if the first fails for some reason)
//returns #factors found

int run_qs(string input_number, vector<mpz_class> & new_factors) {
    int num_found;
    if (cfg.prefer_yafu) {
        if (!(num_found = run_yafu_siqs(input_number, new_factors))) {
            num_found = run_msieve(input_number, new_factors);
        }
    } else {
        if (!(num_found = run_msieve(input_number, new_factors))) {
            num_found = run_yafu_siqs(input_number, new_factors);
        }
    }
    return num_found;
}

//converts from msieve's .fb to ggnfs' .poly format
//returns false if some error occurred

bool convert_poly(string infile, string poly_name) {
    ifstream fi(infile.c_str());
    if (!fi.is_open()) return false;
    string outfile = poly_name + ".poly";
    ofstream fo(outfile.c_str());
    if (!fo.is_open()) {
        fi.close();
        return false;
    }

    fo << "name: " << poly_name << endl;
    fo << "type: gnfs" << endl;

    map<string, pair<string, bool> > args; //map<msieve_arg_name, pair<ggnfs_arg_name, arg_is_ok> >
    args["N"] = make_pair("n", false);
    args["SKEW"] = make_pair("skew", false);
    args["R0"] = make_pair("Y0", false);
    args["R1"] = make_pair("Y1", false);
    args["A0"] = make_pair("c0", false);
    args["A1"] = make_pair("c1", true);
    args["A2"] = make_pair("c2", true);
    args["A3"] = make_pair("c3", true);
    args["A4"] = make_pair("c4", true);
    args["A5"] = make_pair("c5", true); //A5 is optional (quartics are ok)
    args["A6"] = make_pair("c6", true); //A6 is optional (sextics are ok)

    string line, name;
    while (fi >> name) {
        getline(fi, line);
        if (args.count(name)) {
            fo << args[name].first << ": " << line << endl;
            args[name].second = true; //this arg is ok
        } else {
            fo << "# " << name << " " << line << endl; //unknown line. copy it as a comment
        }
    }

    fi.close();
    fo.close();

    for (map < string, pair < string, bool> >::iterator i = args.begin(); i != args.end(); ++i) {
        if (!i->second.second) {
            cout << "WARNING: didn't find required parameter: " << i->first << endl;
            delete_file(outfile); //delete this poly file and let ggnfs find its own poly
            return false;
        }
    }

    return true;
}

//runs msieve to find a gnfs poly

void run_msieve_polyfind(string input_number, string poly_name) {
    run_command(cfg.msieve_cmd + " -v -np " + input_number);
    convert_poly("msieve.fb", poly_name);
}

string checkpoint_path;

bool initialize_factor_checkpoint(const mpz_class &sequence) {
    checkpoint_path = cfg.result_file_prefix + sequence.get_str() + ".ckp";
    ofstream touch(checkpoint_path.c_str(), ios::app | ios::binary);
    if (!touch.is_open()) {
        log_and_print("ERROR: cannot create or write factor checkpoint: " + checkpoint_path + "\n");
        return false;
    }
    touch.close();

    //read once, drop duplicates and non-numeric lines, rewrite only if something was dropped
    vector<mpz_class> unique_factors;
    bool changed = false;
    {
        set<mpz_class> seen;
        ifstream input(checkpoint_path.c_str(), ios::binary);
        string line;
        while (getline(input, line)) {
            if (!line.empty() && line[line.size() - 1] == '\r') line.erase(line.size() - 1);
            if (line.empty() || !isnumber(line)) {
                changed = true;
                continue;
            }
            mpz_class factor(line);
            if (factor <= 1 || !seen.insert(factor).second) {
                changed = true;
                continue;
            }
            unique_factors.push_back(factor);
        }
    }
    if (!changed) return true;
    ofstream output(checkpoint_path.c_str(), ios::trunc | ios::binary);
    if (!output.is_open()) {
        log_and_print("ERROR: cannot rewrite factor checkpoint: " + checkpoint_path + "\n");
        return false;
    }
    for (size_t i = 0; i < unique_factors.size(); ++i) output << unique_factors[i].get_str() << "\n";
    output.close();
    if (output.fail()) {
        log_and_print("ERROR: cannot rewrite factor checkpoint: " + checkpoint_path + "\n");
        return false;
    }
    return true;
}

void checkpoint_factor(const mpz_class &factor) {
    if (checkpoint_path.empty() || factor <= 1) return;
    {
        //scan the file instead of caching its contents in memory
        const string wanted = factor.get_str();
        ifstream input(checkpoint_path.c_str(), ios::binary);
        string line;
        while (getline(input, line)) {
            if (!line.empty() && line[line.size() - 1] == '\r') line.erase(line.size() - 1);
            if (line == wanted) return;
        }
    }
    run_command("echo " + factor.get_str() + " >> " + quote_path(checkpoint_path));
}

//run cado-nfs using CADO

int run_gnfs(string input_number, vector<mpz_class> & new_factors) {
    log_msg("\n", false);
    log_and_print("c" + tostring(input_number.size()) + ": running gnfs (CADO)...\n");
    if (input_number.empty() || !isnumber(input_number)) {
        log_and_print("ERROR: invalid GNFS input number\n");
        return 0;
    }
    if (aliqueit_working_directory.empty()) {
        log_and_print("ERROR: working directory was not initialized\n");
        return 0;
    }
    string dir = aliqueit_working_directory + "/gnfs_" + input_number;
    DirectoryStatus status = directory_status(dir);
    if (status == DIRECTORY_ERROR) return 0;

    const size_t initial_factor_count = new_factors.size();
    string logfile, command;
    int num_found = 0;
    if (status == DIRECTORY_EXISTS) {
        if (!find_unique_file(dir, ".log", logfile)) {
            log_and_print("ERROR: incomplete CADO-NFS working directory; stopping: " + dir + "\n");
            exit(EXIT_FAILURE);
        }
        if (!ifstream(logfile.c_str()).is_open()) {
            log_and_print("ERROR: cannot read CADO-NFS log; stopping: " + logfile + "\n");
            exit(EXIT_FAILURE);
        }
        num_found = find_log_factors_cado(logfile, input_number, "Factors:", "Factors:", new_factors);
        if (!num_found) {
            string snapshot;
            if (!find_latest_snapshot(dir, snapshot)) {
                log_and_print("ERROR: incomplete CADO-NFS working directory; stopping: " + dir + "\n");
                exit(EXIT_FAILURE);
            }
            command = cfg.cadonfs_cmd + " " + quote_path(snapshot);
        }
    } else {
        if (!ensure_directory(dir)) return 0;
        command = cfg.cadonfs_cmd + " " + input_number + " workdir=" + quote_path(dir);
    }
    if (!num_found) {
        // Redirect CADO-NFS output to temp file to avoid cluttering aliqueit.log
        command = command + " > " + quote_path(cfg.cado_tempfile) + " 2>&1";

        int command_status = run_command(command);

        if (command_status != 0) {
            log_and_print("ERROR: CADO-NFS failed for " + input_number + "\n");
        }
        if (!find_unique_file(dir, ".log", logfile)) {
            log_and_print("ERROR: incomplete CADO-NFS working directory; stopping: " + dir + "\n");
            exit(EXIT_FAILURE);
        }
        if (!ifstream(logfile.c_str()).is_open()) {
            log_and_print("ERROR: cannot read CADO-NFS log; stopping: " + logfile + "\n");
            exit(EXIT_FAILURE);
        }
        vector<mpz_class> command_factors;
        num_found = find_log_factors_cado(logfile, input_number, "Factors:", "Factors:", command_factors);
        if (!num_found) {
            string snapshot;
            if (!find_latest_snapshot(dir, snapshot)) {
                log_and_print("ERROR: incomplete CADO-NFS working directory; stopping: " + dir + "\n");
                exit(EXIT_FAILURE);
            }
        }
        if (command_status != 0) return 0;
        new_factors.insert(new_factors.end(), command_factors.begin(), command_factors.end());
    }
    if (!num_found) {
        cout << "WARNING: couldn't find factor in CADO logfile" << endl;
    } else {
        check_interrupt();
        for (size_t i = initial_factor_count; i < new_factors.size(); ++i)
            checkpoint_factor(new_factors[i]);
        check_interrupt();
        // Clean up CADO-NFS temp file
        delete_file(cfg.cado_tempfile);
        if (!remove_directory_tree(dir)) {
            log_and_print("WARNING: CADO-NFS working directory was not completely removed: " + dir + "\n");
        }
    }
    return num_found;
}

//prints a log msg and adds <factor> to <factors>

void found_factor(mpz_class & factor, vector<pair<mpz_class, int> > & factors) {
    checkpoint_factor(factor);
    log_msg("*** prp" + tostring(factor.get_str().size()) + " = " + factor.get_str() + "\n");
    factors.push_back(make_pair(factor, 1));
}

void log_cofactor(mpz_class & n) {
    if (n != 1) {
        log_msg("\n", false);
        log_msg("Cofactor " + n.get_str() + " (" + tostring(n.get_str().size()) + " digits)\n");
    }
}

//tests <new_factors> against <n> and if valid adds them to <factors> and removes them from <n>

void add_factors(mpz_class & n, vector<pair<mpz_class, int> > & factors, vector<mpz_class> & new_factors, bool nowarn_invalid) {
    vector<mpz_class> empty_dummy;
    for (size_t j = 0; j < new_factors.size(); ++j) {
        if (!mpz_divisible_p(n.get_mpz_t(), new_factors[j].get_mpz_t())) {
            //check if gcd>1
            mpz_gcd(new_factors[j].get_mpz_t(), n.get_mpz_t(), new_factors[j].get_mpz_t());
            if (new_factors[j] == 1) {
                if (!nowarn_invalid) {
                    log_and_print("WARNING: factor doesn't divide n\n");
                }
                continue;
            }
        }
        mpz_divexact(n.get_mpz_t(), n.get_mpz_t(), new_factors[j].get_mpz_t());
        if (mpz_probab_prime_p(new_factors[j].get_mpz_t(), 25)) {
            found_factor(new_factors[j], factors);
            // try if factor divides again
            while (mpz_divisible_p(n.get_mpz_t(), new_factors[j].get_mpz_t())) {
                found_factor(new_factors[j], factors);
                mpz_divexact(n.get_mpz_t(), n.get_mpz_t(), new_factors[j].get_mpz_t());
            }
        } else {
            checkpoint_factor(new_factors[j]);
            log_msg("*** c" + tostring(new_factors[j].get_str().size()) + " = " + new_factors[j].get_str() + "\n");
            factor(new_factors[j], factors, empty_dummy, false); //factor the found factor further and add its prime components to <factors>
        }
    }
    new_factors.clear();
    log_cofactor(n);
}

//factors <n> and returns its prime components (with exponents) in <factors>.
//vector<pair<p_i,x_i> >, n = product(p_i^x_i)

bool factor(mpz_class n, vector<pair<mpz_class, int> > & factors, vector<mpz_class> & new_factors,
        bool clear_factors, int max_cofactor, int max_ecm_level, const factordb_lookup_context *fdb) {
    const mpz_class original = n;
    if (clear_factors) {
        // copy old factors and try them on new n, maybe we are lucky
        if (factors.size()) {
            vector<mpz_class> old_factors;
            for (size_t j = 0; j < factors.size(); ++j) {
                old_factors.push_back(factors[j].first);
            }
            factors.clear();
            add_factors(n, factors, old_factors, true);
        } else {
            factors.clear();
        }
    }
    if (n == 1 || mpz_probab_prime_p(n.get_mpz_t(), 25)) {
        if (n != 1) found_factor(n, factors);
        return true;
    }
    if (new_factors.size()) {
        add_factors(n, factors, new_factors);
    }

    bool trial_success = false;
    for (size_t j = 0; j < trial_primes.size(); ++j) {
        if (j % 100 == 0) check_interrupt();
        while (mpz_divisible_ui_p(n.get_mpz_t(), trial_primes[j])) {
            mpz_class tp(trial_primes[j]);
            found_factor(tp, factors);
            mpz_divexact_ui(n.get_mpz_t(), n.get_mpz_t(), trial_primes[j]);
            trial_success = true;
        }
    }
    for (size_t j = 0; j < mersenne_primes.size(); ++j) {
        while (mpz_divisible_p(n.get_mpz_t(), mersenne_primes[j].second.get_mpz_t())) {
            found_factor(mersenne_primes[j].second, factors);
            mpz_divexact(n.get_mpz_t(), n.get_mpz_t(), mersenne_primes[j].second.get_mpz_t());
            trial_success = true;
        }
    }
    if (trial_success) {
        log_cofactor(n);
    }

    if (fdb && n != 1 && !mpz_probab_prime_p(n.get_mpz_t(), 25)) {
        vector<mpz_class> remote_factors;
        string error;
        bool looked_up = fdb->client->lookup(fdb->sequence, fdb->index, original, n,
                fdb->sequence_view_digits, remote_factors, error);
        check_interrupt();
        if (looked_up) {
            add_factors(n, factors, remote_factors);
        } else {
            cerr << "WARNING: FactorDB lookup failed: " << error << endl;
        }
    }

    if (use_yafu_factor) {
        while (n != 1 && !mpz_probab_prime_p(n.get_mpz_t(), 25)) {
            check_interrupt();
            new_factors.clear();
            string input = n.get_str();
            if (run_rho(n, new_factors)) {
                //found rho factor
            } else if (max_cofactor > 0 && (int) input.size() >= max_cofactor) {
                if (run_yafu_factor(input, new_factors, skip_ecm, true) == 0) {
                    log_msg("*** Max cofactor found... " + input + "\n");
                    return false;
                }
            } else if (run_yafu_factor(input, new_factors, skip_ecm, false)) {
                // yafu factored the number
            } else if (cfg.stop_on_failure) {
                cout << "WARNING: yafu failed to find a factor. This really shouldn't happen." << endl;
                log_msg("*** yafu failed to find a factor. Ending.\n");
                return false;
            } else {
                run_ecm_autoinc(input, new_factors, true);
            }
            add_factors(n, factors, new_factors);
        }
    } else {

        while (n != 1 && !mpz_probab_prime_p(n.get_mpz_t(), 25)) {
            check_interrupt();
            new_factors.clear();
            string input = n.get_str();
            if (run_rho(n, new_factors)) {
                //found rho factor
            } else if (!skip_ecm && run_ecm(input, new_factors, max_ecm_level)) {
                //found ecm factor
            } else if (max_cofactor > 0 && (int) input.size() >= max_cofactor) {
                log_msg("*** Max cofactor found... " + input + "\n");
                return false;
            } else if (input.size() < cfg.gnfs_cutoff) {
                if (!run_qs(input, new_factors)) {
                    if (!cfg.stop_on_failure) {
                        cout << "WARNING: qs failed to find a factor. This really shouldn't happen." << endl
                                << "I'll cheerfully loop and try again though..." << endl;
                    } else {
                      cout << "WARNING: qs failed to find a factor. This really shouldn't happen." << endl;
                      log_msg("*** qs failed to find a factor. Ending.\n");
                      return false;
                    }
                }
            } else { //bring out the big gnfs guns then
                if (!run_gnfs(input, new_factors)) {
                    if (!cfg.stop_on_failure) {
                        cout << "WARNING: gnfs failed to find a factor. This really shouldn't happen." << endl
                                << "I'll just run ecm till the end of time or a factor turns up..." << endl
                                << "Let's hope you don't run out of disk space before either of those." << endl;
                        run_ecm_autoinc(input, new_factors, true);
                    } else {
                        cout << "WARNING: gnfs failed to find a factor. This really shouldn't happen." << endl;
                        log_msg("*** gnfs failed to find a factor. Ending.\n");
                        return false;
                    }
                }
            }
            add_factors(n, factors, new_factors);
        }
    }

    if (n != 1) {
        found_factor(n, factors); //remaining cofactor
    }

    merge_factors(factors); //sorts factors and merges any <p,x>,<p,y> into <p,x+y>
    return true;
}

//get the elf filename corresponding to a sequence number

string get_elf_name(mpz_class & sequence) {
    return cfg.result_file_prefix + sequence.get_str() + ".elf";
}

//calculates <n>=product(<factors>) and <s>=sigma(<n>)
//also verifies that all factors are prime (or rather strongly probably prime)

void sigma(vector<pair<mpz_class, int> > & factors, mpz_class & s, mpz_class & n) {
    mpz_class t, tmp;
    n = 1;
    s = 1;
    for (size_t j = 0; j < factors.size(); ++j) {
        if (!mpz_probab_prime_p(factors[j].first.get_mpz_t(), 25)) {
            log_and_print("\nERROR: factor not prime: " + factors[j].first.get_str() + "\n");
            exit(1);
        }
        t = 1;
        for (int k = 1; k <= factors[j].second; ++k) {
            mpz_pow_ui(tmp.get_mpz_t(), factors[j].first.get_mpz_t(), k);
            t += tmp;
        }
        s *= t;

        mpz_pow_ui(tmp.get_mpz_t(), factors[j].first.get_mpz_t(), factors[j].second);
        n *= tmp;
    }
}

//verifies the integrity of an elf file and updates <index> and <n> for continuing at the end of the file

void parse_elf(mpz_class & seq, int & index, mpz_class & n, mpz_class & last_n, vector<mpz_class> & external_factors, bool only_verify) {
    log_msg("\n\n", false);
    log_and_print("Verifying elf " + seq.get_str() + "\n");
    ifstream f(get_elf_name(seq).c_str());
    if (!f.is_open()) {
        log_and_print("WARNING: couldn't open elf file.\n");
        exit(1);
    }

    streampos line_start_offset = 0;
    index = 0;
    mpz_class vn, smn = seq;
    string line, s, str_n;
    int prev_index = 0;
    bool first_line = true;
    vector<pair<mpz_class, int> > factors;
    while (getline(f, line)) {
        check_interrupt();
        stringstream ss(line);
        char c;
        ss >> index >> c >> str_n >> c;
        n.set_str(str_n, 10);

        cout << "\rVerifying index " << index << "... " << flush;

        string error_header = "\nERROR: @index " + tostring(index) + ": ";
        string warning_header = "\nWARNING: @index " + tostring(index) + ": ";

        if (first_line) {
            if (index) {
                log_and_print(warning_header + "elf doesn't begin with index 0. Can't verify correctness of first line.\n");
            } else if (n != seq) {
                log_and_print(error_header + "value doesn't match sequence number.\n");
                exit(1);
            }
        } else {
            if (prev_index + 1 != index) {
                log_and_print(error_header + "index != prev_index + 1\n");
                exit(1);
            }
            if (smn != n) {
                log_and_print(error_header + "value != sigma - n\n");
                exit(1);
            }
        }
        first_line = false;

        factors.clear();
        while (ss >> ws >> s) {
            if (s == "*") continue;
            size_t o;
            if ((o = s.find('^')) != s.npos) {
                string p = s.substr(0, o);
                string e = s.substr(o + 1);
                if (!isnumber(p) || !isnumber(e)) {
                    log_and_print(error_header + "not a number: " + s + "\n");
                    exit(1);
                }
                factors.push_back(make_pair(mpz_class(p), atoi(e.c_str())));
            } else {
                if (!isnumber(s)) {
                    log_and_print(error_header + "not a number: " + s + "\n");
                    exit(1);
                }
                factors.push_back(make_pair(mpz_class(s), 1));
            }
        }
        sigma(factors, smn, vn);
        smn -= vn;

        if (vn != n) {
            if (!getline(f, line)) {
                f.close();
                if (only_verify) {
                    log_and_print(warning_header + "partial last line.\n");
                    if (cfg.verify_terminations) {
                        exit(1);
                    }
                    return; //don't truncate file if we're only verifying
                }
                log_and_print(warning_header + "partial last line. Resuming...\n");
                //add factors to external_factors
                for (size_t j = 0; j < factors.size(); ++j) {
                    checkpoint_factor(factors[j].first);
                    for (int k = 0; k < factors[j].second; ++k) {
                        external_factors.push_back(factors[j].first);
                    }
                }
                check_interrupt();
                fchsize(get_elf_name(seq), (long) line_start_offset);
                return;
            } else {
                log_and_print(error_header + "product(factors) != value\n");
                exit(1);
            }
        }

        add_and_check_cycle(index, n);
        check_merge(seq, n, index);

        prev_index = index;
        ++index; //start computation at next line if this is the last
        line_start_offset = f.tellg();
    }
    f.close();
    last_n = n;
    n = smn;
    if (only_verify && cfg.verify_terminations && n != 1) {
        log_and_print("\nERROR: @index " + tostring(index-1) + ": " + "sigma(n) != 1\n");
        exit(1);
    }
    log_and_print("Elf " + seq.get_str() + " verified OK!\n");
}

//output a result line to elf file

bool save_result(mpz_class & sequence, string s) {
    ofstream f(get_elf_name(sequence).c_str(), ios::app);
    if (!f.is_open()) {
        cout << "ERROR: couldn't open elf file for writing!" << endl;
        return false;
    }
    f << s;
    f.close();
    if (!f) {
        cout << "ERROR: couldn't write elf file!" << endl;
        return false;
    }
    return true;
}

//Uses sequence checkpoints first, then scans the last 100KB of the log.

void find_previous_factors(const mpz_class & n, vector<mpz_class> & factors) {
    bool found_in_checkpoint = false;
    mpz_class rest = n;
    string line;
    //primes first, then composites that still divide what is left, so subfactors are never skipped
    for (int pass = 0; pass < 2; ++pass) {
        ifstream input(checkpoint_path.c_str(), ios::binary);
        while (getline(input, line)) {
            if (!line.empty() && line[line.size() - 1] == '\r') line.erase(line.size() - 1);
            if (line.empty() || !isnumber(line)) continue;
            mpz_class factor(line);
            if (factor <= 1 || (mpz_probab_prime_p(factor.get_mpz_t(), 25) != 0) != (pass == 0)) continue;
            if (!mpz_divisible_p(rest.get_mpz_t(), factor.get_mpz_t())) continue;
            mpz_divexact(rest.get_mpz_t(), rest.get_mpz_t(), factor.get_mpz_t());
            found_in_checkpoint = true;
            if (find(factors.begin(), factors.end(), factor) != factors.end()) continue;
            factors.push_back(factor);
            cout << "using previously found factor " << factor.get_str() << endl;
        }
    }
    if (found_in_checkpoint) return;

    ifstream f(cfg.log_file.c_str());
    if (!f.is_open()) {
        return;
    }
    f.seekg(-102400, ios_base::end); //parse the last 100KB of the log
    if (f.tellg() == (streampos) - 1) {
        f.clear();
        f.seekg(0); //start at the beginning then
    }
    bool scanning = false;
    mpz_class factor;
    string sn = n.get_str();
    while (getline(f, line)) {
        if (line.find("*** Starting ") != line.npos) {
            scanning = line.find(" " + sn + " ") != line.npos;
        } else if (scanning && (line.find("*** p") != line.npos || line.find("*** c") != line.npos)) {
            //TODO: if this is a composite factor then only use it if we fail to find its subfactors
            size_t o = line.find(" = ");
            if (o != line.npos) {
                factor.set_str(line.substr(o + 3), 10);
                if (mpz_divisible_p(n.get_mpz_t(), factor.get_mpz_t()) &&
                        find(factors.begin(), factors.end(), factor) == factors.end()) {
                    factors.push_back(factor);
                    cout << "using previously found factor " << factor.get_str() << endl;
                }
            }
        }
    }
    f.close();
}

void print_help() {
    cout << "aliqueit " << version << " by Mikael Klasson 2009-2010, http://mklasson.com" << endl
            << "usage: aliqueit [-i <index> <start_value>] [-f <factor>] [-s <start>] [-y] [-e] [-p] [-t] [-u] [-q]" << endl
            << "                [-d <max_digits>] [-c <max_cofactor>] [-r <add_digits>] [-m <max_ecm_level>] [-b]" << endl
            << "                [--reset-state-options] <seq>" << endl
            << "  Computes the aliquot sequence starting at <seq>." << endl
            << "  <factor> will be tested against the next sequence value." << endl
            << "    Multiple factors can be given with multiple -f." << endl
            << "  If no <index> is given the program continues where the elf file ends." << endl
            << "    In this case the elf file is also checked for correctness at startup." << endl
            << "  -y uses YAFU for all factoring after rho" << endl
            << "  -e skips ecm on the current iteration and goes straight to qs/gnfs." << endl
            << "  -p runs at idle priority." << endl
            << "  -q quits after factoring the first number." << endl
            << "  -d quits after sequence reaches <max_digits> digits." << endl
            << "  -c quits after sequence passes ecm with a cofactor of <max_cofactor> or more digits." << endl
            << "  -b with -c and -d quits after a number meets both limits." << endl
            << "  -r with -c or -d (or both) increases max digit/cofactor by <add_digits> if no driver." << endl
            << "  -m ecm will only run to level <max_ecm_level> where '1'=20-digit factor, '2'=25, etc." << endl
            << "  --reset-state-options clears saved factoring and stopping options before applying this command line." << endl
            << "  -s submits iterations <start>+ to FactorDB; 0 resumes from saved state." << endl
            << "  -t quits after verifying elf file integrity." << endl
            << "  -u verifies elf file integrity but also checks for termination (overrides verify_terminations from config file)." << endl;
}

int aliqueit_main(int argc, char ** argv) {
    install_interrupt_handler();
    if (!initialize_working_directory()) return 1;
    if (argc < 2) {
        print_help();
        return 1;
    }

    cfg.read_config_file();

    vector<mpz_class> external_factors; //given on cmdline or found in the log
    mpz_class seq = 0, n = 0, last_n = 0;
    int index = 0;
    bool submit = false;
    int submit_start = 0;
    bool quit_after_first = false; //quit after factoring the first number?
    bool quit_after_verify = false; //quit after verifying elf file integrity?
    int max_cofactor = 0;
    int max_digits = 0;
    int max_ecm_level = 0;
    bool both_digits_and_cofactor = false;
    bool exit_only_with_driver = false;
    int no_driver_extra = 0;
    bool reset_state_options = false;
    bool given_yafu = false, given_cofactor = false, given_digits = false;
    bool given_ecm_level = false, given_both = false, given_driver = false;
    bool given_start = false;

    for (int j = 1; j < argc;) {
        if (argv[j][0] == '-') {
            if (strcmp(argv[j], "--reset-state-options") == 0) {
                reset_state_options = true;
                ++j;
            } else if (argv[j][1] == 'e') {
                skip_ecm = true;
                ++j;
            } else if (argv[j][1] == 'h') {
                print_help();
                return 1;
            } else if (argv[j][1] == 'y') {
                use_yafu_factor = true;
                given_yafu = true;
                ++j;
            } else if (argv[j][1] == 'p') {
                set_priority(0);
                ++j;
            } else if (argv[j][1] == 'q') {
                quit_after_first = true;
                ++j;
            } else if (argv[j][1] == 't') {
                quit_after_verify = true;
                ++j;
            } else if (argv[j][1] == 'u') {
                quit_after_verify = true;
                cfg.verify_terminations = true;
                ++j;
            } else if (argv[j][1] == 's') { //submit elf to Syd's DB
                submit = true;
                if (j + 1 >= argc || !isnumber(argv[j + 1])) {
                    cout << "ERROR: bad/no number given after " << argv[j] << endl;
                    return 1;
                }
                if (!parse_state_integer(argv[j + 1], submit_start)) {
                    cout << "ERROR: invalid submission index: " << argv[j + 1] << endl;
                    return 1;
                }
                j += 2;
            } else if (argv[j][1] == 'f') {
                if (j + 1 >= argc || !isnumber(argv[j + 1])) {
                    cout << "ERROR: bad/no number given after " << argv[j] << endl;
                    return 1;
                }
                external_factors.push_back(mpz_class(argv[j + 1]));
                j += 2;
            } else if (argv[j][1] == 'i') {
                if (j + 2 >= argc || !isnumber(argv[j + 1]) || !isnumber(argv[j + 2])) {
                    cout << "ERROR: bad/no numbers given after " << argv[j] << endl;
                    return 1;
                }
                if (!parse_state_integer(argv[j + 1], index)) {
                    cout << "ERROR: index out of range: " << argv[j + 1] << endl;
                    return 1;
                }
                n.set_str(argv[j + 2], 10);
                given_start = true;
                j += 3;
            } else if (argv[j][1] == 'c') {
                if (j + 1 >= argc || !isnumber(argv[j + 1])) {
                    cout << "ERROR: bad/no numbers given after " << argv[j] << endl;
                    return 1;
                }
                if (!parse_state_integer(argv[j + 1], max_cofactor)) {
                    cout << "ERROR: invalid max cofactor: " << argv[j + 1] << endl;
                    return 1;
                }
                given_cofactor = true;
                j += 2;
            } else if (argv[j][1] == 'd') {
                if (j + 1 >= argc || !isnumber(argv[j + 1])) {
                    cout << "ERROR: bad/no numbers given after " << argv[j] << endl;
                    return 1;
                }
                if (!parse_state_integer(argv[j + 1], max_digits)) {
                    cout << "ERROR: invalid max digits: " << argv[j + 1] << endl;
                    return 1;
                }
                given_digits = true;
                j += 2;
            } else if (argv[j][1] == 'm') {
                if (j + 1 >= argc || !isnumber(argv[j + 1])) {
                    cout << "ERROR: bad/no numbers given after " << argv[j] << endl;
                    return 1;
                }
                if (!parse_state_integer(argv[j + 1], max_ecm_level)) {
                    cout << "ERROR: invalid max ECM level: " << argv[j + 1] << endl;
                    return 1;
                }
                given_ecm_level = true;
                j += 2;
            } else if (argv[j][1] == 'b') {
                both_digits_and_cofactor = true;
                given_both = true;
                j++;
            } else if (argv[j][1] == 'r') {
                if (j + 1 >= argc || !isnumber(argv[j + 1])) {
                    cout << "ERROR: bad/no numbers given after " << argv[j] << endl;
                    return 1;
                }
                exit_only_with_driver = true;
                if (!parse_state_integer(argv[j + 1], no_driver_extra)) {
                    cout << "ERROR: invalid extra digits: " << argv[j + 1] << endl;
                    return 1;
                }
                given_driver = true;
                j += 2;
            } else {
                cout << "ERROR: unknown switch: " << argv[j] << endl;
                return 1;
            }
        } else {
            seq.set_str(argv[j], 10);
            ++j;
        }
    }
    if (seq == 0) {
        cout << "ERROR: no <seq> specified." << endl;
        return 1;
    }
#ifdef _WIN32
    factordb_client fdb(cfg.factordb_token, version);
#else
    factordb_client fdb(cfg.factordb_token, version, factordb_transport(),
            []() { return interrupt_requested != 0; });
#endif
    const string state_path = cfg.result_file_prefix + seq.get_str() + ".state";
    if (submit) {
        string error;
        bool submitted = factordb_submit_elf(fdb, get_elf_name(seq), state_path, submit_start, error);
        check_interrupt();
        if (!submitted) {
            cerr << "ERROR: FactorDB submission failed: " << error << endl;
            return 1;
        }
        return 0;
    }
    if (index && n == 0) {
        cout << "ERROR: index given, but no start value." << endl;
        return 1;
    }
    if (quit_after_verify) {
        if (index || n != 0) {
            cout << "ERROR: verify mode doesn't accept index parameters." << endl;
            return 1;
        }
        if (cfg.verify_terminations && cfg.detect_merge) {
          cout << "ERROR: verify_terminations mode needs detect_merge to be off." << endl;
          return 1;
        }
        parse_elf(seq, index, n, last_n, external_factors, true); //verify elf file
        check_interrupt();
        return 0; //return OK. Any error will have triggered an exit( 1 ) already
    }
    sequence_state state;
    bool state_exists = false;
    if (!state.load(state_path, state_exists)) return 1;
    if (reset_state_options) state.options = sequence_options();
    if (given_yafu) state.options.use_yafu = true;
    if (given_cofactor) state.options.max_cofactor = max_cofactor;
    if (given_digits) state.options.max_digits = max_digits;
    if (given_ecm_level) state.options.max_ecm_level = max_ecm_level;
    if (given_both) state.options.both_limits = true;
    if (given_driver) {
        state.options.require_driver = true;
        state.options.no_driver_extra = no_driver_extra;
    }
    use_yafu_factor = state.options.use_yafu;
    max_cofactor = state.options.max_cofactor;
    max_digits = state.options.max_digits;
    max_ecm_level = state.options.max_ecm_level;
    both_digits_and_cofactor = state.options.both_limits;
    exit_only_with_driver = state.options.require_driver;
    no_driver_extra = exit_only_with_driver ? state.options.no_driver_extra : 0;

    if (cfg.factordb_import && !given_start) {
        const string elf_path = get_elf_name(seq);
        struct stat info;
        if (stat(elf_path.c_str(), &info) != 0) {
            if (errno != ENOENT) {
                cerr << "ERROR: cannot inspect ELF file: " << strerror(errno) << endl;
                return 1;
            }
            string error;
            bool imported = fdb.import_sequence(seq, elf_path, error);
            check_interrupt();
            if (!imported) {
                cerr << "ERROR: FactorDB import failed: " << error << endl;
                return 1;
            }
        }
    }
    if (!initialize_factor_checkpoint(seq)) return 1;
    if (!index && n == 0) {
        n = seq;
        parse_elf(seq, index, n, last_n, external_factors, false); //verify elf and resume from end...
    }
    if (!index && n != seq) {
        cout << "ERROR: index 0 must have start value == <seq>." << endl;
        return 1;
    }

    if (!state_exists) {
        state.starting_index = index;
        state.submission_index = index;
    }
    if (!state.save(state_path)) return 1;

    precalc_trial_primes();
    precalc_mersenne_primes();

    cout << "seq = " << seq.get_str() << endl;
    cout << "index = " << index << endl;
    cout << "value = " << n.get_str() << " (" << n.get_str().size() << " digits)" << endl;

    vector<pair<mpz_class, int> > factors; //vector<pair<p_i,x_i> >, n = product(p_i^x_i)

    find_previous_factors(n, external_factors);

    for (; n != 1; ++index) {
        check_interrupt();
        bool max_digits_reached = false;
        bool require_both_digits_and_cofactor = both_digits_and_cofactor && max_digits > 0 && max_cofactor > 0;
        int curr_max_cofactor = 0;

        // do trial division here to find small factors, so we can identify the driver
        // this is a bit of a waste since factor() also does it, but it's too messy to try to share the code
        mpz_class n_tmp = n;
        int sm_fac[128];
        memset(sm_fac, 0, sizeof (sm_fac));
        for (size_t j = 0; j < trial_primes.size() && trial_primes[j] <= 127; ++j) {
            while (mpz_divisible_ui_p(n_tmp.get_mpz_t(), trial_primes[j])) {
                sm_fac[ trial_primes[j] ]++;
                mpz_divexact_ui(n_tmp.get_mpz_t(), n_tmp.get_mpz_t(), trial_primes[j]);
            }
        }
        // do trial devision with first 8 precalculated mersenne primes, factor() does it again, see comment above
        // this should not overlap with the factors tested above!
        int mp_fac[8];
        memset(mp_fac, 0, sizeof (mp_fac));
        bool found_mp_fac = false;
        for (size_t j = 0; j < mersenne_primes.size() && j < 8; ++j) {
            while (mpz_divisible_p(n_tmp.get_mpz_t(), mersenne_primes[j].second.get_mpz_t())) {
                mp_fac[j]++;
                mpz_divexact(n_tmp.get_mpz_t(), n_tmp.get_mpz_t(), mersenne_primes[j].second.get_mpz_t());
                found_mp_fac = true;
            }
        }

        string driver = "No driver";
        bool found_driver;

        log_msg("*** max_digits =  " + tostring(max_digits) + " no_driver_extra =  " + tostring(no_driver_extra) + " n.size() = " + tostring(n.get_str().size()) +"\n");

        // Real drivers will set found_driver to true, and beneficial patterns will set it to false.
        // For guides, we set the default here so that if we're below the digit cutoff we'll keep going,
        // and above it we'll stop.
        if (max_digits > 0 && (int) n.get_str().size() >= max_digits + no_driver_extra)
            found_driver = true;
        else
            found_driver = false;

        if (sm_fac[2] == 1 && sm_fac[3] == 1) {
            driver = "Driver: 2 * 3";
            found_driver = true;
        } else if (sm_fac[2] == 2 && sm_fac[7] == 1) {
            driver = "Driver: 2^2 * 7";
            found_driver = true;
        } else if (sm_fac[2] == 4 && sm_fac[31] == 1) {
            driver = "Driver: 2^4 * 31";
            found_driver = true;
        } else if (sm_fac[2] == 6 && sm_fac[127] == 1) {
            driver = "Driver: 2^6 * 127";
            found_driver = true;
        } else if (sm_fac[2] == 3 && sm_fac[3] == 1 &&
                sm_fac[5] == 1) {
            driver = "Driver: 2^3 * 3 * 5";
            found_driver = true;
        } else if (sm_fac[2] == 3 && sm_fac[3] == 1 &&
                sm_fac[7] == 1) {
            driver = "Driver: 2^3 * 3 * 7";
            found_driver = true;
        } else if (sm_fac[2] == 5 && sm_fac[3] == 1 &&
                sm_fac[7] == 1) {
            driver = "Driver: 2^5 * 3 * 7";
            found_driver = true;
        } else if (sm_fac[2] == 9 && sm_fac[3] == 1 &&
                sm_fac[11] == 1 && sm_fac[31] == 1) {
            driver = "Driver: 2^9 * 3 * 11 * 31";
            found_driver = true;
        } else if (sm_fac[2] == 3 && sm_fac[3] == 1) {
            driver = "Driver: 2^3 * 3";
            found_driver = true;
        } else if (sm_fac[2] == 2 && sm_fac[3] != 0) {
            driver = "Guide: 2^2 with 3";
        } else if (sm_fac[2] == 3 && sm_fac[5] == 1) {
            driver = "Guide: 2^3 * 5";
        } else if (sm_fac[2] == 3 && sm_fac[7] == 1) {
            driver = "Guide: 2^3 * 7";
        } else if (sm_fac[2] == 3 && sm_fac[3] != 0) {
            driver = "Guide: 2^3 with 3";
        } else if (sm_fac[2] == 5 && sm_fac[3] == 1) {
            driver = "Guide: 2^5 * 3";
        } else if (sm_fac[2] == 8 && sm_fac[3] == 0 &&
                sm_fac[5] == 0 && sm_fac[7] == 1 &&
                sm_fac[73] == 1) {
            driver = "Guide: 2^8 * 7 * 73";
        } else if (sm_fac[2] == 1 && sm_fac[3] == 0) {
            driver = "Downdriver!";
            found_driver = false;
        } else if (sm_fac[3] == 0) {
            driver = "No 3";
            found_driver = false;
        } else if (sm_fac[2] >= 8) {
            driver = "Large power of 2";
            found_driver = false;
        }

        if (found_mp_fac) {
            driver = "Driver: 2^" + tostring(sm_fac[2]);
            for (size_t j = 0; j < 8; ++j) {
                if (mp_fac[j] == 1) {
                    driver += " * M" + tostring(mersenne_primes[j].first);
                } else if (mp_fac[j] >= 2) {
                    driver += " * M" + tostring(mersenne_primes[j].first) + "^" + tostring(mp_fac[j]);
                }
            }
            found_driver = true;
        }

        // If the sequence decreased, I don't care what pattern we found -- keep going!
        if (n < last_n) {
            driver = "Decreased!";
            found_driver = false;
        }

        cout << "next driver: " << driver << "\r";

        log_msg("\n\n\n", false);
        if (max_digits > 0 && (int) n.get_str().size() >= max_digits) {
            if (require_both_digits_and_cofactor || (!found_driver && exit_only_with_driver)) {
                max_digits_reached = true;
            } else {
                check_interrupt();
                log_msg("*** Max digits " + tostring(max_digits) + " reached for " + seq.get_str() + ":" + tostring(index) +
                        " = " + n.get_str() + " (" + tostring(n.get_str().size()) + " digits)\n");
                cout << endl << "Max digits reached" << endl;
                exit(0);
            }
        }

        log_msg("*** Starting " + seq.get_str() + ":" + tostring(index) + " = " + n.get_str() + " (" + tostring(n.get_str().size()) + " digits)\n");
        curr_max_cofactor = max_cofactor;
        if ((require_both_digits_and_cofactor && !max_digits_reached) || (!found_driver && exit_only_with_driver)) {
            //For this case we don't have both so want a zero max_cofactor to do full factoring
            curr_max_cofactor = 0;
        }
        log_msg("*** found_driver =  " + (string)(found_driver?"true":"false") + " driver = " + driver +"\n");
        log_msg("*** curr_max_cofactor =  " + tostring(curr_max_cofactor) + " max_cofactor = " + tostring(max_cofactor) +"\n");
        // factor the current index and save the return value
        factordb_lookup_context lookup = {&fdb, seq, index, cfg.factordb_sequence_view_digits};
        bool res_factor = factor(n, factors, external_factors, true, curr_max_cofactor, max_ecm_level,
                cfg.factordb_lookup ? &lookup : NULL);

        check_interrupt();
        merge_factors(factors);

        // save the current index to file even if it is incomplete
        string msg1 = tostring(index) + " .\t ";
        string msg2 = n.get_str() + " = ";
        for (size_t j = 0; j < factors.size(); ++j) {
            if (j) msg2 += " * ";
            msg2 += factors[j].first.get_str() + (factors[j].second > 1 ? ("^" + tostring(factors[j].second)) : "");
        }
        string msg3 = " : " + driver;
        check_interrupt();
        if (!save_result(seq, msg1 + msg2 + "\n")) return 1;
        check_interrupt();
        if (cfg.factordb_report) {
            string error;
            bool submitted = factordb_submit_elf(fdb, get_elf_name(seq), state_path, 0, error);
            check_interrupt();
            if (!submitted)
                cerr << "WARNING: FactorDB submission failed: " << error << endl;
        }
        msg1.replace(msg1.find('\t'),1,6-floor(log10((index == 0 ? 1 : index)) + 1),' ');
        cout << msg1 << (factors.size() == 1 && factors[0].second == 1 ? "prp" : "c") << n.get_str().size() << " = " << msg2 << msg3 << endl;

        // look at the return value from factor again we may have to exit
        if (!res_factor) {
            check_interrupt();
            if (require_both_digits_and_cofactor) {
                log_msg("*** Max cofactor size " + tostring(max_cofactor) + " and max digits " + tostring(max_digits) +
                        " reached for sequence " + seq.get_str() + ":" + tostring(index) + " = " + n.get_str()
                        + " (" + tostring(n.get_str().size()) + " digits)\n");
                cout << endl << "Max digits and cofactor reached" << endl;
            } else {
                log_msg("*** Max cofactor size " + tostring(max_cofactor) + " reached for sequence " + seq.get_str()
                        + ":" + tostring(index) + " = " + n.get_str() + " (" + tostring(n.get_str().size()) + " digits)\n");
                cout << endl << "Max cofactor reached" << endl;
            }
            exit(0);
        }

        mpz_class s, verify_n;
        sigma(factors, s, verify_n); //calculate sigma(n) and verify_n = product(factors)

        if (n != verify_n) {
            log_and_print("ERROR: product(factors) != value\n");
            exit(1);
        }

        add_and_check_cycle(index, n);
        check_merge(seq, n, index);

        last_n = n;
        n = s - n; //next sequence value

        skip_ecm = false; //reset flag to do ecm again

        if (quit_after_first) {
            check_interrupt();
            exit(0);
        }
    }

    check_interrupt();
    log_and_print("Woah! Sequence actually ended. It's probably just a bug in the code. ;)\n");

    return 0;
}
