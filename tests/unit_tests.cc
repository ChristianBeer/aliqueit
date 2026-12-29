#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>
#include <vector>
#ifndef _WIN32
#include <limits.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

#include "aliqueit.h"
#include "cfg.h"
#include "misc.h"
#include "sequence_state.h"

namespace {

int failures = 0;
int checks = 0;
std::string fixture_directory;
std::string test_executable;

const char * const test_files[] = {
    "aliqueit.ini",
    "unit_source.txt",
    "unit_append.txt",
    "unit_resize.txt",
    "unit_log.txt",
    "factor.log",
    "msieve.log",
    "cadonfs.log",
    "test.log",
    "unit_ecm.log",
    "unit_ecm_parsed.log",
    "unit_ecm_output.log",
    "unit_auto_ecm.log",
    "mock_ecm_calls.txt",
    "unit_poly.fb",
    "unit_poly.poly",
    "unit_bad_poly.fb",
    "unit_bad_poly.poly",
    "aliqueit.log"
};

void check(bool condition, const std::string& description) {
    ++checks;
    if (condition) {
        std::cout << "[PASS] " << description << '\n';
    } else {
        ++failures;
        std::cerr << "[FAIL] " << description << '\n';
    }
}

bool write_file(const std::string& filename, const std::string& contents) {
    std::ofstream file(filename.c_str(), std::ios::binary);
    file << contents;
    return file.good();
}

std::string read_file(const std::string& filename) {
    std::ifstream file(filename.c_str(), std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>());
}

bool file_exists(const std::string& filename) {
    std::ifstream file(filename.c_str(), std::ios::binary);
    return file.good();
}

std::string fixture_path(const std::string& filename) {
    return fixture_directory + "/" + filename;
}

size_t count_occurrences(const std::string& text, const std::string& value) {
    size_t count = 0;
    size_t position = 0;
    while ((position = text.find(value, position)) != std::string::npos) {
        ++count;
        position += value.size();
    }
    return count;
}

size_t file_size(const std::string& filename) {
    std::ifstream file(filename.c_str(), std::ios::binary | std::ios::ate);
    return file.is_open() ? static_cast<size_t>(file.tellg()) : 0;
}

mpz_class reconstruct(const std::vector<std::pair<mpz_class, int> >& factors) {
    mpz_class product = 1;
    for (size_t i = 0; i < factors.size(); ++i) {
        mpz_class power;
        mpz_pow_ui(power.get_mpz_t(), factors[i].first.get_mpz_t(), factors[i].second);
        product *= power;
    }
    return product;
}

mpz_class product(const std::vector<mpz_class>& factors) {
    mpz_class result = 1;
    for (size_t i = 0; i < factors.size(); ++i) {
        result *= factors[i];
    }
    return result;
}

void clean_test_files() {
    for (size_t i = 0; i < sizeof(test_files) / sizeof(test_files[0]); ++i) {
        std::remove(test_files[i]);
    }
}

void test_misc_helpers() {
    check(trim(" \t hello world \r\n") == "hello world", "trim removes surrounding whitespace");
    check(trim(" \t\r\n").empty(), "trim handles all-whitespace input");
    check(trim("already trimmed") == "already trimmed", "trim preserves non-whitespace content");

    check(tolower("AlIQueIt") == "aliqueit", "tolower converts ASCII uppercase letters");
    check(isnumber("0123456789"), "isnumber accepts digits");
    check(!isnumber("12a34"), "isnumber rejects non-digit characters");

    check(maketwodigit(7) == "07", "maketwodigit pads single-digit values");
    check(maketwodigit(12) == "12", "maketwodigit preserves two-digit values");
    check(scientify(1000000) == "1e6", "scientify converts trailing zeroes to an exponent");
    check(scientify(1234000) == "1234e3", "scientify retains significant trailing digits");
    check(scientify(0) == "0", "scientify preserves zero");

    check(urlencode("a b") == "a+b", "urlencode converts spaces to plus signs");
    check(urlencode("a/b?c") == "a%2fb%3fc", "urlencode escapes reserved ASCII characters");
}

void test_misc_file_helpers() {
    check(write_file("unit_source.txt", "first\nsecond\n"), "create append source fixture");
    check(write_file("unit_append.txt", "existing\n"), "create append destination fixture");
    append_file("unit_source.txt", "unit_append.txt");
    check(read_file("unit_append.txt") == "existing\nfirst\nsecond\n", "append_file appends source lines");

    check(write_file("unit_resize.txt", "abcdef"), "create file-size fixture");
    fchsize("unit_resize.txt", 3);
    check(file_size("unit_resize.txt") == 3, "fchsize truncates a file");
    delete_file("unit_resize.txt");
    check(!file_exists("unit_resize.txt"), "delete_file removes a file");
}

void test_config_defaults() {
    const cfg_t defaults;
    check(defaults.trial_cutoff == 10000, "configuration defaults to trial cutoff 10000");
    check(defaults.gnfs_cutoff == 99, "configuration defaults to NFS cutoff 99");
    check(defaults.detect_merge, "configuration enables merge detection by default");
    check(!defaults.stop_on_failure, "configuration retries failures by default");
    check(defaults.prefer_yafu, "configuration prefers YAFU by default");
    check(!defaults.use_ecmpy, "configuration disables ecm.py by default");
    check(defaults.result_file_prefix == "alq_", "configuration defaults to the alq_ result prefix");
}

void test_config_file() {
    const std::string config_contents =
            "# comment\n"
            "[general]\n"
            "  TrIaL_CuToFf = 1234\n"
            "PREFER_YAFU = false\n"
            "qs_k = -0.5\n"
            "result_file_prefix = test_\n";
    check(write_file("aliqueit.ini", config_contents), "create configuration fixture");

    cfg_t parsed;
    parsed.read_config_file();
    check(parsed.trial_cutoff == 1234, "configuration parser trims whitespace and ignores argument case");
    check(!parsed.prefer_yafu, "configuration parser reads boolean values");
    check(parsed.qs_k == -0.5f, "configuration parser reads signed floating-point values");
    check(parsed.result_file_prefix == "test_", "configuration parser reads string values");
    std::remove("aliqueit.ini");
}

void test_sequence_state() {
    const std::string path = "unit_sequence.state";
    sequence_state state;
    state.starting_index = 12;
    state.submission_index = 12;
    state.options.max_digits = 80;
    state.unknown_attributes["future"] = "value=other";
    check(state.save(path), "save sequence state");
#ifndef _WIN32
    struct stat mode_info;
    check(chmod(path.c_str(), 0600) == 0 && state.save(path) &&
            stat(path.c_str(), &mode_info) == 0 && (mode_info.st_mode & 0777) == 0600,
            "replacing state preserves file permissions");
#endif
    sequence_state loaded;
    bool exists = false;
    check(loaded.load(path, exists) && exists && loaded.starting_index == 12 &&
            loaded.submission_index == 12 && loaded.options.max_digits == 80 &&
            loaded.unknown_attributes["future"] == "value=other",
            "load sequence state and preserve unknown attributes");
    check(write_file(path, "starting_index = 2\nsubmission_index = 2\nmax_digits = 999999999999999999999999\n") &&
            !loaded.load(path, exists), "reject out-of-range state values");
    check(write_file(path, "starting_index = 2\nstarting_index = 3\nsubmission_index = 2\n") &&
            !loaded.load(path, exists), "reject duplicate state attributes");
    std::remove(path.c_str());
}

void test_factor_helpers() {
    std::vector<std::pair<mpz_class, int> > factors;
    factors.push_back(std::make_pair(mpz_class(5), 1));
    factors.push_back(std::make_pair(mpz_class(2), 1));
    factors.push_back(std::make_pair(mpz_class(2), 2));
    factors.push_back(std::make_pair(mpz_class(3), 1));
    merge_factors(factors);
    check(factors.size() == 3
            && factors[0].first == 2 && factors[0].second == 3
            && factors[1].first == 3 && factors[1].second == 1
            && factors[2].first == 5 && factors[2].second == 1,
            "merge_factors sorts and combines repeated primes");

    mpz_class rho_input = 1022117;
    std::vector<mpz_class> rho_factors;
    const int rho_count = rho(rho_input, rho_factors, 1, 15000);
    check(rho_count > 0 && rho_factors.size() == static_cast<size_t>(rho_count)
            && rho_factors[0] > 1 && rho_factors[0] < rho_input
            && mpz_divisible_p(rho_input.get_mpz_t(), rho_factors[0].get_mpz_t()),
            "rho finds a non-trivial factor of a small composite");

    precalc_trial_primes();
    precalc_mersenne_primes();

    std::vector<std::pair<mpz_class, int> > factored;
    std::vector<mpz_class> new_factors;
    check(factor(mpz_class(360), factored, new_factors), "factor succeeds for a small composite");
    check(reconstruct(factored) == 360, "factor output reconstructs the input");
    check(factored.size() == 3
            && factored[0].first == 2 && factored[0].second == 3
            && factored[1].first == 3 && factored[1].second == 2
            && factored[2].first == 5 && factored[2].second == 1,
            "factor returns prime powers with merged exponents");

    factored.clear();
    check(factor(mpz_class(97), factored, new_factors)
            && factored.size() == 1 && factored[0].first == 97 && factored[0].second == 1,
            "factor handles a prime input");

    mpz_class remaining = 12;
    factored.clear();
    new_factors.clear();
    new_factors.push_back(2);
    add_factors(remaining, factored, new_factors);
    check(remaining == 3 && new_factors.empty()
            && factored.size() == 2
            && factored[0].first == 2 && factored[1].first == 2,
            "add_factors removes repeated valid factors");

    remaining = 15;
    factored.clear();
    new_factors.clear();
    new_factors.push_back(7);
    add_factors(remaining, factored, new_factors);
    check(remaining == 15 && factored.empty() && new_factors.empty(),
            "add_factors ignores a non-dividing candidate");

    factored.clear();
    factored.push_back(std::make_pair(mpz_class(2), 3));
    factored.push_back(std::make_pair(mpz_class(3), 2));
    mpz_class sigma_value, sigma_product;
    sigma(factored, sigma_value, sigma_product);
    check(sigma_product == 72 && sigma_value == 195,
            "sigma calculates the divisor sum and reconstructed value");
}

std::string mock_ecm_command(const std::string& factor_b1) {
    return "\"" + test_executable + "\" --mock-ecm \""
            + fixture_path("ecm_no_factor_found.log") + "\" "
            + factor_b1;
}

void test_ecm_autoinc() {
    const cfg_t saved_cfg = cfg;
    cfg.ecm_cmd = mock_ecm_command("0");
    cfg.ecm_depth = "1 4";
    cfg.ecm_tempfile = "unit_ecm_output.log";
    cfg.log_file = "unit_auto_ecm.log";
    std::remove("mock_ecm_calls.txt");
    write_file("unit_ecm_output.log", "stale output\n");

    std::vector<mpz_class> factors;
    const int no_factor_count = run_ecm_autoinc("8051", factors);
    const std::string expected_all_curves =
            "-one -c 1 1000\n"
            "-one -c 1 1032\n"
            "-one -c 1 1064\n"
            "-one -c 1 1097\n";
    const std::string all_curve_calls = read_file("mock_ecm_calls.txt");
    const std::string all_curve_output = read_file("unit_ecm_output.log");
    check(no_factor_count == 0 && factors.empty(),
            "auto-increasing ECM completes all configured curves when no factor is found");
    check(all_curve_calls == expected_all_curves,
            "auto-increasing ECM calls once per curve with increasing B1 as the final argument");
    check(count_occurrences(all_curve_output, "GMP-ECM 7.0.7") == 4,
            "auto-increasing ECM appends each run to the same temporary log");

    std::remove("mock_ecm_calls.txt");
    cfg.ecm_depth = "1 5";
    cfg.ecm_cmd = mock_ecm_command("1064");
    factors.clear();
    const int factor_count = run_ecm_autoinc("8051", factors);
    const std::string expected_until_factor =
            "-one -c 1 1000\n"
            "-one -c 1 1032\n"
            "-one -c 1 1064\n";
    check(factor_count == 1 && factors.size() == 1 && factors[0] == 83,
            "auto-increasing ECM returns the factor found during a run");
    check(read_file("mock_ecm_calls.txt") == expected_until_factor,
            "auto-increasing ECM stops after checking the run that finds a factor");
    check(read_file("unit_ecm_output.log").find("Factor found: 83") != std::string::npos,
            "auto-increasing ECM retains factor-found output in its temporary log");

    cfg = saved_cfg;
}

#ifndef _WIN32
bool gnfs_exits_with_failure(const std::string& input) {
    std::cout.flush();
    std::cerr.flush();
    pid_t child = fork();
    if (child == -1) return false;
    if (child == 0) {
        std::vector<mpz_class> factors;
        run_gnfs(input, factors);
        _exit(0);
    }
    int status;
    if (waitpid(child, &status, 0) != child) return false;
    return WIFEXITED(status) && WEXITSTATUS(status) == EXIT_FAILURE;
}

void test_gnfs() {
    char original[PATH_MAX];
    char executable[PATH_MAX];
    char temporary[] = "unit cado 'XXXXXX";
    if (!getcwd(original, sizeof(original)) ||
            !realpath(test_executable.c_str(), executable) || !mkdtemp(temporary)) {
        check(false, "create isolated GNFS test directory");
        return;
    }
    if (chdir(temporary) != 0) {
        check(false, "enter isolated GNFS test directory");
        rmdir(temporary);
        return;
    }
    if (!initialize_working_directory()) {
        check(false, "initialize GNFS working directory");
        chdir(original);
        rmdir(temporary);
        return;
    }
    const cfg_t saved_cfg = cfg;
    cfg.makedir_cmd = "command-that-must-not-be-run";
    cfg.log_file = "aliqueit.log";
    cfg.save_log = true;
    const std::string log_before_missing = read_file("aliqueit.log");
    check(directory_status("native directory") == DIRECTORY_MISSING &&
            read_file("aliqueit.log") == log_before_missing,
            "directory status reports a missing directory without logging");
    check(ensure_directory("native directory") && ensure_directory("native directory"),
            "native directory creation accepts new and existing directories");
    check(directory_status("native directory") == DIRECTORY_EXISTS,
            "directory status recognizes an existing directory");
    check(write_file("not_a_directory", "existing file"), "create directory conflict fixture");
    check(directory_status("not_a_directory") == DIRECTORY_ERROR,
            "directory status rejects an existing file");
    check(directory_status("not_a_directory/child") == DIRECTORY_ERROR,
            "directory status reports inspection errors");
    check(!ensure_directory("not_a_directory") && read_file("not_a_directory") == "existing file",
            "native directory creation rejects existing files");
    check(!ensure_directory("missing_parent/child"),
            "native directory creation reports a missing parent");
    check(write_file("native directory/sentinel", "untouched") &&
            symlink("native directory", "linked_directory") == 0,
            "create linked directory fixture");
    check(!remove_directory_tree("linked_directory") &&
            read_file("native directory/sentinel") == "untouched",
            "directory cleanup refuses a linked root");
    std::remove("linked_directory");
    std::remove("native directory/sentinel");
    std::remove("not_a_directory");
    rmdir("native directory");
    std::remove("aliqueit.log");
    mpz_class number = mpz_class("260938498861057") * mpz_class("588120598053661")
            * mpz_class("760926063870977") * mpz_class("773951836515617");
    const std::string input = number.get_str();
    const std::string dir = "gnfs_" + input;
    const std::string logfile = dir + "/arbitrary.log";
    std::vector<mpz_class> factors;
    check(write_file("outside_sentinel", "untouched"), "create GNFS cleanup sentinel");
    cfg.cadonfs_cmd = "\"" + std::string(executable) + "\" --mock-cado success";
    check(run_gnfs(input, factors) == 4 && product(factors) == number
            && read_file("aliqueit.log").find("Square Root: Factors:") != std::string::npos,
            "GNFS passes an absolute workdir and parses the CADO factor log");
    check(read_file("aliqueit.log").find("ERROR:") == std::string::npos,
            "GNFS starts without logging an error for a missing workdir");
    check(access(dir.c_str(), F_OK) != 0 && read_file("outside_sentinel") == "untouched",
            "GNFS removes successful workdir without following links");
    char after[PATH_MAX];
    std::string expected = std::string(original) + "/" + temporary;
    check(getcwd(after, sizeof(after)) && expected == after,
            "GNFS leaves the current directory unchanged");
    if (mkdir("other", 0700) == 0 && chdir("other") == 0) {
        factors.clear();
        cfg.cadonfs_cmd = "\"" + std::string(executable) + "\" --mock-cado cached";
        check(run_gnfs(input, factors) == 4 && product(factors) == number,
                "GNFS uses the initialized working directory after a directory change");
        check(access(("../" + dir).c_str(), F_OK) != 0,
                "GNFS removes the initialized workdir after success");
        std::remove("aliqueit.log");
        chdir("..");
        rmdir("other");
    } else {
        check(false, "create directory for GNFS working directory test");
    }

    check(ensure_directory(dir) && write_file(logfile,
            "Info:Square Root: Factors: 260938498861057 588120598053661 "
            "760926063870977 773951836515617\n"),
            "create completed CADO workdir");
    factors.clear();
    cfg.cadonfs_cmd = "\"" + std::string(executable) + "\" --mock-cado failure";
    check(run_gnfs(input, factors) == 4 && product(factors) == number &&
            access(dir.c_str(), F_OK) != 0,
            "GNFS reuses existing factors without running CADO");

    const std::string snapshot = dir + "/custom name.parameters_snapshot.0";
    check(ensure_directory(dir) && write_file(logfile, "CADO progress\n") &&
            write_file(snapshot, "snapshot"), "create interrupted CADO workdir");
    factors.clear();
    cfg.cadonfs_cmd = "\"" + std::string(executable) + "\" --mock-cado resume";
    check(run_gnfs(input, factors) == 4 && product(factors) == number &&
            access(dir.c_str(), F_OK) != 0,
            "GNFS resumes from the absolute snapshot path and removes the workdir");

    check(ensure_directory(dir) && write_file(logfile, "CADO progress\n") &&
            write_file(snapshot, "snapshot") &&
            write_file(dir + "/other.parameters_snapshot.0", "older") &&
            write_file(dir + "/custom name.parameters_snapshot.1", "older") &&
            write_file(dir + "/custom name.parameters_snapshot.9", "older") &&
            write_file(dir + "/custom name.parameters_snapshot.10", "snapshot") &&
            write_file(dir + "/custom name.parameters_snapshot.100.bak", "not a snapshot") &&
            write_file(dir + "/custom name.parameters_snapshot.99x", "not a snapshot") &&
            write_file(dir + "/.parameters_snapshot.999", "not a snapshot") &&
            mkdir((dir + "/custom name.parameters_snapshot.999").c_str(), 0700) == 0,
            "create numbered CADO snapshots and non-snapshot files");
    factors.clear();
    cfg.cadonfs_cmd = "\"" + std::string(executable) + "\" --mock-cado resume-ten";
    check(run_gnfs(input, factors) == 4 && product(factors) == number &&
            access(dir.c_str(), F_OK) != 0,
            "GNFS selects the highest numbered regular snapshot");

    check(ensure_directory(dir) && write_file(logfile, "CADO progress\n") &&
            write_file(dir + "/custom name.parameters_snapshot.9", "older") &&
            write_file(dir + "/custom name.parameters_snapshot.184467440737095516160", "snapshot"),
            "create snapshots with a large sequence number");
    factors.clear();
    cfg.cadonfs_cmd = "\"" + std::string(executable) + "\" --mock-cado resume-big";
    check(run_gnfs(input, factors) == 4 && product(factors) == number &&
            access(dir.c_str(), F_OK) != 0,
            "GNFS compares snapshot numbers beyond integer limits");

    check(ensure_directory(dir) && write_file(logfile, "CADO progress\n"),
            "create incomplete CADO workdir");
    factors.clear();
    check(gnfs_exits_with_failure(input) && file_exists(logfile) &&
            read_file("aliqueit.log").find("incomplete CADO-NFS working directory; stopping") != std::string::npos,
            "GNFS logs and exits when the resume snapshot is missing");
    check(write_file(snapshot, "snapshot") &&
            write_file(dir + "/other.parameters_snapshot.00", "snapshot"),
            "create ambiguous CADO snapshots");
    check(gnfs_exits_with_failure(input) && file_exists(snapshot),
            "GNFS exits and retains workdir when resume snapshots are ambiguous");
    std::remove((dir + "/other.parameters_snapshot.00").c_str());
    check(write_file(dir + "/other.log", "other log"), "create ambiguous existing CADO logs");
    check(gnfs_exits_with_failure(input) && file_exists(snapshot) && file_exists(logfile),
            "GNFS exits and retains workdir when existing logs are ambiguous");
    std::remove((dir + "/other.log").c_str());
    std::remove(logfile.c_str());
    check(gnfs_exits_with_failure(input) && file_exists(snapshot),
            "GNFS exits and retains workdir when the existing log is missing");
    check(write_file(logfile, "CADO progress\n"), "restore interrupted CADO log");
    cfg.cadonfs_cmd = "\"" + std::string(executable) + "\" --mock-cado resume-fail";
    check(run_gnfs(input, factors) == 0 && factors.empty() && file_exists(snapshot) && file_exists(logfile),
            "GNFS retains workdir when resuming CADO fails");
    std::remove(snapshot.c_str());
    std::remove(logfile.c_str());
    rmdir(dir.c_str());

    factors.clear();
    cfg.cadonfs_cmd = "\"" + std::string(executable) + "\" --mock-cado invalid";
    check(gnfs_exits_with_failure(input),
            "GNFS exits on malformed output without a resume snapshot");
    check(file_exists(logfile), "GNFS retains the workdir when no factors are found");
    std::remove(logfile.c_str());
    rmdir(dir.c_str());
    cfg.cadonfs_cmd = "\"" + std::string(executable) + "\" --mock-cado unsplit";
    check(gnfs_exits_with_failure(input),
            "GNFS exits on unsplit output without a resume snapshot");
    std::remove(logfile.c_str());
    rmdir(dir.c_str());
    cfg.cadonfs_cmd = "\"" + std::string(executable) + "\" --mock-cado multiple";
    check(gnfs_exits_with_failure(input) && file_exists(logfile),
            "GNFS exits and retains ambiguous log files from CADO");
    std::remove(logfile.c_str());
    std::remove((dir + "/other.log").c_str());
    rmdir(dir.c_str());
    cfg.cadonfs_cmd = "\"" + std::string(executable) + "\" --mock-cado missing";
    check(gnfs_exits_with_failure(input) && access(dir.c_str(), F_OK) == 0,
            "GNFS exits and retains workdir if CADO produces no log");
    rmdir(dir.c_str());
    cfg.cadonfs_cmd = "\"" + std::string(executable) + "\" --mock-cado no-factor";
    check(run_gnfs(input, factors) == 0 && factors.empty() &&
            file_exists(dir + "/custom name.parameters_snapshot.3"),
            "GNFS retains a workdir with a newer snapshot when CADO finds no factors");
    std::remove((dir + "/custom name.parameters_snapshot.3").c_str());
    std::remove(logfile.c_str());
    rmdir(dir.c_str());
    cfg.cadonfs_cmd = "\"" + std::string(executable) + "\" --mock-cado failure-with-factor";
    check(run_gnfs(input, factors) == 0 && factors.empty() && file_exists(logfile),
            "GNFS retains completed output when CADO exits unsuccessfully");
    std::remove(logfile.c_str());
    rmdir(dir.c_str());
    cfg.cadonfs_cmd = "\"" + std::string(executable) + "\" --mock-cado failure";
    check(gnfs_exits_with_failure(input) && access(dir.c_str(), F_OK) == 0,
            "GNFS exits when CADO fails and leaves an incomplete workdir");
    cfg = saved_cfg;
    std::remove("aliqueit.log");
    std::remove("outside_sentinel");
    rmdir(dir.c_str());
    chdir(original);
    rmdir(temporary);
    check(initialize_working_directory(), "restore working directory initialization");
}

int run_checkpoint_cli(const std::string& executable, const std::string& index,
        const std::string& value, const std::string& sequence) {
    std::cout.flush();
    std::cerr.flush();
    pid_t child = fork();
    if (child == -1) return -1;
    if (child == 0) {
        if (!freopen("checkpoint_output.txt", "w", stdout) ||
                !freopen("checkpoint_output.txt", "a", stderr)) _exit(127);
        if (index.empty()) {
            execl(executable.c_str(), executable.c_str(), "-e", "-q",
                    sequence.c_str(), static_cast<char *>(NULL));
            _exit(127);
        }
        execl(executable.c_str(), executable.c_str(), "-e", "-i", index.c_str(), value.c_str(),
                "-q", sequence.c_str(), static_cast<char *>(NULL));
        _exit(127);
    }
    int status;
    if (waitpid(child, &status, 0) != child || !WIFEXITED(status)) return -1;
    return WEXITSTATUS(status);
}

int run_state_cli(const std::string& executable, const std::vector<std::string>& arguments) {
    std::cout.flush();
    std::cerr.flush();
    pid_t child = fork();
    if (child == -1) return -1;
    if (child == 0) {
        if (!freopen("state_output.txt", "w", stdout) ||
                dup2(fileno(stdout), fileno(stderr)) == -1) _exit(127);
        setenv("HTTPS_PROXY", "http://127.0.0.1:1", 1);
        setenv("https_proxy", "http://127.0.0.1:1", 1);
        setenv("NO_PROXY", "", 1);
        setenv("no_proxy", "", 1);
        std::vector<char *> args;
        args.push_back(const_cast<char *>(executable.c_str()));
        for (size_t i = 0; i < arguments.size(); ++i)
            args.push_back(const_cast<char *>(arguments[i].c_str()));
        args.push_back(NULL);
        execv(executable.c_str(), &args[0]);
        _exit(127);
    }
    int status;
    if (waitpid(child, &status, 0) != child || !WIFEXITED(status)) return -1;
    return WEXITSTATUS(status);
}

void test_state_cli() {
    char original[PATH_MAX];
    char test_path[PATH_MAX];
    char temporary[] = "unit_state_XXXXXX";
    if (!getcwd(original, sizeof(original)) || !realpath(test_executable.c_str(), test_path) ||
            !mkdtemp(temporary)) {
        check(false, "create state test directory");
        return;
    }
    std::string executable = test_path;
    executable = executable.substr(0, executable.find_last_of('/')) + "/aliqueit";
    if (chdir(temporary) != 0) {
        check(false, "enter state test directory");
        rmdir(temporary);
        return;
    }
    check(write_file("aliqueit.ini", "result_file_prefix = unit_\ndetect_merge = false\n"),
            "create state CLI configuration");
    const char *first[] = {"-i", "10", "1", "-y", "-m", "3", "-c", "4", "-d", "5",
            "-b", "-r", "0", "-e", "-q", "6"};
    check(run_state_cli(executable, std::vector<std::string>(first, first + sizeof(first) / sizeof(first[0]))) == 0,
            "create state with command-line options");
    std::string text = read_file("unit_6.state");
    check(text.find("starting_index = 10\n") != std::string::npos &&
            text.find("submission_index = 10\n") != std::string::npos &&
            text.find("use_yafu = true\n") != std::string::npos &&
            text.find("max_ecm_level = 3\n") != std::string::npos &&
            text.find("max_cofactor = 4\n") != std::string::npos &&
            text.find("max_digits = 5\n") != std::string::npos &&
            text.find("both_limits = true\n") != std::string::npos &&
            text.find("require_driver = true\n") != std::string::npos &&
            text.find("no_driver_extra = 0\n") != std::string::npos,
            "state records starting index and all persistent options");
    check(write_file("unit_6.state", text + "future_attribute = retained\n"),
            "add unknown state attribute");
    const char *override_args[] = {"-i", "11", "1", "-d", "2", "6"};
    check(run_state_cli(executable, std::vector<std::string>(override_args, override_args + 6)) == 0,
            "resume with an option override");
    text = read_file("unit_6.state");
    check(text.find("starting_index = 10\n") != std::string::npos &&
            text.find("submission_index = 10\n") != std::string::npos &&
            text.find("max_digits = 2\n") != std::string::npos &&
            text.find("max_ecm_level = 3\n") != std::string::npos &&
            text.find("future_attribute = retained\n") != std::string::npos &&
            read_file("state_output.txt").find("WARNING: unknown state attribute") != std::string::npos,
            "override persists while original index and unknown attributes survive");
    const char *reset_args[] = {"-i", "12", "1", "--reset-state-options", "-d", "1", "6"};
    check(run_state_cli(executable, std::vector<std::string>(reset_args, reset_args + 7)) == 0,
            "reset saved options and supply a new option");
    text = read_file("unit_6.state");
    check(text.find("use_yafu = false\n") != std::string::npos &&
            text.find("max_ecm_level = 0\n") != std::string::npos &&
            text.find("max_cofactor = 0\n") != std::string::npos &&
            text.find("max_digits = 1\n") != std::string::npos &&
            text.find("both_limits = false\n") != std::string::npos &&
            text.find("require_driver = false\n") != std::string::npos &&
            text.find("starting_index = 10\n") != std::string::npos,
            "reset clears saved options before applying explicit overrides");
    const char *resume_args[] = {"-i", "13", "12", "-q", "6"};
    check(run_state_cli(executable, std::vector<std::string>(resume_args, resume_args + 5)) == 0 &&
            read_file("state_output.txt").find("Max digits reached") != std::string::npos,
            "saved stopping limit affects a subsequent run");
    check(write_file("unit_2.elf", "0 .\t 2 = 2\n"), "create existing sequence");
    const char *resume_elf[] = {"2"};
    check(run_state_cli(executable, std::vector<std::string>(resume_elf, resume_elf + 1)) == 0 &&
            read_file("unit_2.state").find("starting_index = 1\nsubmission_index = 1\n") != std::string::npos,
            "first observed starting index comes from ELF resume");
    check(write_file("unit_2.state", "invalid state\n"), "create invalid state fixture");
    check(write_file("aliqueit.ini", "result_file_prefix = unit_\ndetect_merge = false\n"
            "factordb_import = true\nfactordb_lookup = true\nfactordb_report = true\n"),
            "enable FactorDB for mode tests");
    const char *verify[] = {"-t", "2"};
    const char *terminate[] = {"-u", "2"};
    check(run_state_cli(executable, std::vector<std::string>(verify, verify + 2)) == 0 &&
            run_state_cli(executable, std::vector<std::string>(terminate, terminate + 2)) == 0 &&
            read_file("unit_2.state") == "invalid state\n",
            "verification and termination tests do not access state or FactorDB");
    const char *explicit_start[] = {"-i", "1", "1", "17"};
    check(run_state_cli(executable, std::vector<std::string>(explicit_start, explicit_start + 4)) == 0 &&
            read_file("state_output.txt").find("FactorDB import failed") == std::string::npos,
            "explicit starting index bypasses FactorDB import");
    check(write_file("aliqueit.ini", "result_file_prefix = unit_\ndetect_merge = false\n"
            "factordb_import = true\n") &&
            write_file("unit_12.elf", "0 .\t 12 = 2^2 * 3\n1 .\t 16 = 2^2\n"),
            "create imported partial ELF fixture");
    const char *resume_import[] = {"-q", "12"};
    check(run_state_cli(executable, std::vector<std::string>(resume_import, resume_import + 2)) == 0 &&
            read_file("unit_12.elf") == "0 .\t 12 = 2^2 * 3\n1 .\t 16 = 2^4\n" &&
            read_file("unit_12.state").find("starting_index = 1\n") != std::string::npos,
            "existing imported ELF resumes from its incomplete term");
    const char *submit[] = {"-s", "0", "2"};
    check(write_file("unit_2.elf", "") &&
            run_state_cli(executable, std::vector<std::string>(submit, submit + 3)) != 0 &&
            read_file("unit_2.state") == "invalid state\n",
            "submission rejects an empty ELF without modifying state");
    check(run_state_cli(executable, std::vector<std::string>(resume_elf, resume_elf + 1)) != 0 &&
            read_file("unit_2.state") == "invalid state\n",
            "invalid state stops a normal run without overwriting it");
    check(ensure_directory("unit_3.state"), "create unwritable state path fixture");
    const char *unwritable[] = {"-i", "1", "1", "3"};
    check(run_state_cli(executable, std::vector<std::string>(unwritable, unwritable + 4)) != 0 &&
            read_file("state_output.txt").find("ERROR: state file") != std::string::npos,
            "unwritable state stops a normal run");
    rmdir("unit_3.state");
    const char *files[] = {"aliqueit.ini", "aliqueit.log", "state_output.txt",
            "unit_6.ckp", "unit_6.elf", "unit_6.state",
            "unit_2.ckp", "unit_2.elf", "unit_2.state",
            "unit_12.ckp", "unit_12.elf", "unit_12.state",
            "unit_17.ckp", "unit_17.state"};
    for (size_t i = 0; i < sizeof(files) / sizeof(files[0]); ++i) std::remove(files[i]);
    chdir(original);
    check(rmdir(temporary) == 0, "remove state test directory");
}

void test_factor_checkpoint() {
    char original[PATH_MAX];
    char test_path[PATH_MAX];
    char temporary[] = "unit_checkpoint_XXXXXX";
    if (!getcwd(original, sizeof(original)) || !realpath(test_executable.c_str(), test_path) ||
            !mkdtemp(temporary)) {
        check(false, "create checkpoint test directory");
        return;
    }
    std::string executable = test_path;
    executable = executable.substr(0, executable.find_last_of('/')) + "/aliqueit";
    if (chdir(temporary) != 0) {
        check(false, "enter checkpoint test directory");
        rmdir(temporary);
        return;
    }
    const std::string config =
            "result_file_prefix = unit_\nstop_on_failure = true\n"
            "ecm_cmd = false\nyafu_cmd = false\nmsieve_cmd = false\nnull_device = /dev/null\n";
    check(write_file("aliqueit.ini", config + "trial_cutoff = 2\n") &&
            write_file("aliqueit.log", "*** Starting 8051:0 = 8051 (4 digits)\n*** prp2 = 83\n"),
            "create legacy short log fixture");
    check(run_checkpoint_cli(executable, "0", "8051", "8051") == 0 &&
            read_file("checkpoint_output.txt").find("using previously found factor 83") != std::string::npos &&
            read_file("unit_8051.ckp") == "83\n97\n",
            "short-log fallback recovers and checkpoints factors");

    check(write_file("aliqueit.log", std::string(110000, 'x') + "\n") &&
            run_checkpoint_cli(executable, "1", "8383", "8051") == 0 &&
            read_file("checkpoint_output.txt").find("using previously found factor 83") != std::string::npos &&
            read_file("unit_8051.ckp") == "83\n97\n101\n",
            "checkpoint reuses factors across indices beyond the log window");

    check(write_file("aliqueit.ini", config + "trial_cutoff = 200\n") &&
            write_file("aliqueit.log", "*** Starting 8051:1 = 8383 (4 digits)\n*** prp2 = 83\n") &&
            run_checkpoint_cli(executable, "1", "8383", "9999") == 0 &&
            read_file("checkpoint_output.txt").find("using previously found factor 83") != std::string::npos &&
            read_file("unit_9999.ckp") == "83\n101\n",
            "log fallback reuses factors by value when the checkpoint has none");

    check(write_file("unit_8383.ckp", "83\n83\njunk\n101\n") &&
            write_file("unit_8383.elf", "0 .\t 8383 = 83\n") &&
            run_checkpoint_cli(executable, "", "", "8383") == 0 &&
            read_file("unit_8383.ckp") == "83\n101\n" &&
            read_file("checkpoint_output.txt").find("factor doesn't divide n") == std::string::npos,
            "checkpoint is deduplicated at startup and not duplicated by ELF or applied factors");
    std::remove("unit_8383.ckp");

    check(write_file("unit_9995.ckp", "83\n") &&
            write_file("aliqueit.log", "*** Starting 8051:1 = 8383 (4 digits)\n*** prp3 = 101\n") &&
            run_checkpoint_cli(executable, "1", "8383", "9995") == 0 &&
            read_file("checkpoint_output.txt").find("using previously found factor 101") == std::string::npos,
            "log fallback is skipped when the checkpoint matched");
    check(write_file("aliqueit.log", ""), "reset log fixture");

    check(write_file("unit_9998.ckp", "junk\n\n-5\n83\n") &&
            run_checkpoint_cli(executable, "1", "8383", "9998") == 0 &&
            read_file("checkpoint_output.txt").find("using previously found factor 83") != std::string::npos,
            "non-numeric checkpoint lines are ignored");

    check(ensure_directory("unit_9997.ckp") &&
            run_checkpoint_cli(executable, "1", "8383", "9997") != 0 &&
            read_file("checkpoint_output.txt").find("cannot create or write factor checkpoint") != std::string::npos,
            "unwritable checkpoint stops startup");

    check(write_file("aliqueit.ini", config + "trial_cutoff = 2\n") &&
            write_file("unit_7777.ckp", "8383\r\n83\r\n") &&
            run_checkpoint_cli(executable, "1", "8383", "7777") == 0 &&
            read_file("unit_7777.elf").find("8383 = 83 * 101") != std::string::npos,
            "checkpoint reads CRLF and applies subfactors before their composite");

    check(write_file("unit_8383.elf", "0 .\t 8383 = 83\n") &&
            run_checkpoint_cli(executable, "", "", "8383") == 0 &&
            read_file("unit_8383.ckp") == "83\n101\n" &&
            read_file("unit_8383.elf").find("8383 = 83 * 101") != std::string::npos,
            "partial ELF factors are checkpointed and reused on resume");

    check(write_file("aliqueit.ini", config + "trial_cutoff = 200\nresult_file_prefix = unit 'prefix_\n") &&
            run_checkpoint_cli(executable, "1", "8383", "7776") == 0 &&
            read_file("unit 'prefix_7776.ckp") == "83\n101\n",
            "shell append quotes checkpoint paths with spaces and apostrophes");

    mpz_class cado_number = mpz_class("260938498861057") * mpz_class("588120598053661")
            * mpz_class("760926063870977") * mpz_class("773951836515617");
    const std::string cado_input = cado_number.get_str();
    const std::string cado_dir = "gnfs_" + cado_input;
    const std::string cado_config = config + "trial_cutoff = 2\ngnfs_cutoff = 1\ncadonfs_cmd = \""
            + std::string(test_path) + "\" --mock-cado ";
    check(write_file("aliqueit.ini", cado_config + "success\n") &&
            run_checkpoint_cli(executable, "0", cado_input, cado_input) == 0 &&
            access(cado_dir.c_str(), F_OK) != 0 &&
            read_file("unit_" + cado_input + ".ckp") ==
                    "260938498861057\n588120598053661\n760926063870977\n773951836515617\n",
            "CADO factors are checkpointed before its workdir is removed");
    std::remove(("unit_" + cado_input + ".ckp").c_str());
    std::remove(("unit_" + cado_input + ".elf").c_str());
    std::remove(("unit_" + cado_input + ".state").c_str());

    const char *files[] = {"aliqueit.ini", "aliqueit.log", "checkpoint_output.txt",
            "unit_8051.ckp", "unit_8051.elf", "unit_9999.ckp", "unit_9999.elf", "unit_9998.ckp", "unit_9998.elf", "unit_9997.ckp", "unit_9995.ckp", "unit_9995.elf",
            "unit_7777.ckp", "unit_7777.elf", "unit_8383.ckp", "unit_8383.elf",
            "unit 'prefix_7776.ckp", "unit 'prefix_7776.elf",
            "unit_8051.state", "unit_9999.state", "unit_9998.state", "unit_9995.state",
            "unit_7777.state", "unit_8383.state", "unit 'prefix_7776.state"};
    for (size_t i = 0; i < sizeof(files) / sizeof(files[0]); ++i) std::remove(files[i]);
    chdir(original);
    check(rmdir(temporary) == 0, "remove checkpoint test directory");
}

#endif

void test_log_parsers_and_polynomial_conversion() {
    const std::string generic_log =
            "Factoring input 12\n"
            "prp = 5\n"
            "Factoring input 8051\n"
            "factor prp = 83\n"
            "factor prp = 97\n"
            "factor prp = 89\n";
    check(write_file("unit_log.txt", generic_log), "create generic log fixture");

    std::vector<mpz_class> factors;
    cfg.save_log = false;
    check(find_log_factors("unit_log.txt", "8051", " prp", " = ", factors) == 2
            && factors.size() == 2 && factors[0] == 83 && factors[1] == 97,
            "generic log parser reads factors from the matching input section");

    factors.clear();
    check(find_log_factors("unit_log.txt", "999", " prp", " = ", factors, false) == 0
            && factors.empty(),
            "generic log parser returns no factors for a missing input");

    check(write_file("unit_log.txt", "other result=83 97\nCADO result=83 97\n"),
            "create CADO marker fixture");
    factors.clear();
    check(find_log_factors_cado("unit_log.txt", "8051", "CADO", "result=", factors) == 2
            && factors.size() == 2 && factors[0] == 83 && factors[1] == 97,
            "CADO parser uses the supplied line marker and factor prefix");
    factors.clear();
    check(find_log_factors_cado("unit_log.txt", "8051", "missing", "result=", factors) == 0
            && factors.empty(),
            "CADO parser ignores lines without the required marker");

    const std::string yafu_input = "136554001484206664091940942975942909449347548867";
    const std::string yafu_fixture = read_file(fixture_path("yafu_factor_found.log"));
    check(!yafu_fixture.empty(), "load YAFU factor-found fixture");
    check(write_file("factor.log", yafu_fixture), "stage YAFU fixture as factor.log");
    factors.clear();
    check(find_log_factors("factor.log", yafu_input, " prp", " = ", factors) == 2
            && factors.size() == 2
            && factors[0] == mpz_class("2397608008541716788346011429165608899")
            && factors[1] == mpz_class("56954264833"),
            "YAFU fixture parses through the factor.log parser path");

    const std::string msieve_input = "811505191102445039375290833964366350318476944736797";
    const std::string msieve_fixture = read_file(fixture_path("msieve_factor_found.log"));
    check(!msieve_fixture.empty(), "load msieve factor-found fixture");
    check(write_file("msieve.log", msieve_fixture), "stage msieve fixture as msieve.log");
    factors.clear();
    check(find_log_factors("msieve.log", msieve_input, "factor:", "factor:", factors) == 2
            && factors.size() == 2
            && factors[0] == mpz_class("2943360793864529")
            && factors[1] == mpz_class("275707005676652817147401559007156493"),
            "msieve fixture parses through the msieve.log parser path");

    const std::string msieve_input2 = "188415347670701244245271021804412957080274299631";
    const std::string msieve_fixture2 = read_file(fixture_path("msieve_two_factors_found.log"));
    check(!msieve_fixture2.empty(), "load msieve two-factors-found fixture");
    check(write_file("msieve.log", msieve_fixture2), "stage two factor msieve fixture as msieve.log");
    factors.clear();
    check(find_log_factors("msieve.log", msieve_input2, "factor:", "factor:", factors) == 3
            && factors.size() == 3
            && factors[0] == mpz_class("2981324657")
            && factors[1] == mpz_class("555364293469")
            && factors[2] == mpz_class("113796538116018386683228907"),
            "msieve two factors fixture parses through the msieve.log parser path");

    const char * const pending_fixtures[][4] = {
        {"cadonfs_factor_found.log", "cadonfs.log", "factor:", "factor:"},
        {"test_factor_found.log", "test.log", "factor:", "factor:"}
    };
    for (size_t i = 0; i < sizeof(pending_fixtures) / sizeof(pending_fixtures[0]); ++i) {
        const std::string source_name = pending_fixtures[i][0];
        if (!file_exists(fixture_path(source_name))) {
            std::cout << "[SKIP] " << source_name << " not supplied yet\n";
            continue;
        }

        const std::string contents = read_file(fixture_path(source_name));
        const std::string log_name = pending_fixtures[i][1];
        check(write_file(log_name, contents), "stage " + source_name + " as " + log_name);
        factors.clear();
        const int parsed_count = find_log_factors(log_name, yafu_input,
                pending_fixtures[i][2], pending_fixtures[i][3], factors, false);
        check(parsed_count > 0 && product(factors) == mpz_class(yafu_input),
                source_name + " parses a complete factorization");
    }

    const std::string ecm_input = "104655862122354307567759132623128116680463492488985427989";
    const std::string ecm_no_factor_fixture = read_file(fixture_path("ecm_no_factor_found.log"));
    check(!ecm_no_factor_fixture.empty(), "load GMP-ECM no-factor fixture");
    check(write_file("unit_ecm.log", ecm_no_factor_fixture), "stage no-factor fixture as ECM log");
    cfg.log_file = "unit_ecm_parsed.log";
    std::remove("unit_ecm_parsed.log");
    factors.clear();
    check(find_log_factors_gmp_ecm("unit_ecm.log", ecm_input, "Factor found", ": ", factors) == 0
            && factors.empty(),
            "GMP-ECM no-factor fixture returns no factors");
    check(!file_exists("unit_ecm_parsed.log"),
            "GMP-ECM no-factor fixture does not log any curve output");

    const std::string ecm_factor_fixture_path = fixture_path("ecm_factor_found.log");
    if (!file_exists(ecm_factor_fixture_path)) {
        std::cout << "[SKIP] ecm_factor_found.log not supplied yet\n";
    } else {
        const std::string ecm_factor_fixture = read_file(ecm_factor_fixture_path);
        check(write_file("unit_ecm.log", ecm_factor_fixture), "stage factor-found fixture as ECM log");
        factors.clear();
        const int ecm_factor_count = find_log_factors_gmp_ecm(
                "unit_ecm.log", ecm_input, "Factor found", ": ", factors);
        check(ecm_factor_count > 0 && factors.size() == static_cast<size_t>(ecm_factor_count),
                "GMP-ECM factor-found fixture parses its factors");
        const std::string parsed_ecm_log = read_file("unit_ecm_parsed.log");
        check(parsed_ecm_log.find("Curve ") != std::string::npos,
                "GMP-ECM factor-found fixture logs the curve containing each factor");
    }

    const std::string poly_fixture =
            "N 1000036000099\n"
            "SKEW 1.25\n"
            "R0 1\n"
            "R1 2\n"
            "A0 3\n"
            "A1 4\n"
            "EXTRA fixture-value\n";
    check(write_file("unit_poly.fb", poly_fixture), "create polynomial fixture");
    check(convert_poly("unit_poly.fb", "unit_poly"), "convert_poly accepts required polynomial fields");
    const std::string converted_poly = read_file("unit_poly.poly");
    check(converted_poly.find("n:  1000036000099") != std::string::npos
            && converted_poly.find("skew:  1.25") != std::string::npos
            && converted_poly.find("c0:  3") != std::string::npos
            && converted_poly.find("# EXTRA  fixture-value") != std::string::npos,
            "convert_poly maps known fields and preserves unknown fields as comments");

    check(write_file("unit_bad_poly.fb", "N 1000036000099\nSKEW 1\nR0 1\nR1 2\n"),
            "create incomplete polynomial fixture");
    check(!convert_poly("unit_bad_poly.fb", "unit_bad_poly")
            && !file_exists("unit_bad_poly.poly"),
            "convert_poly rejects missing required fields and removes partial output");
}

} // namespace

int run_mock_ecm(int argc, char ** argv) {
    if (argc < 8) return 2;

    std::ofstream calls("mock_ecm_calls.txt", std::ios::app);
    for (int i = 4; i < argc; ++i) {
        if (i > 4) calls << ' ';
        calls << argv[i];
    }
    calls << '\n';
    calls.close();

    const int factor_b1 = std::atoi(argv[3]);
    const int current_b1 = std::atoi(argv[argc - 1]);
    if (factor_b1 && factor_b1 == current_b1) {
        std::cout << "Using B1=" << current_b1 << '\n'
                  << "Factor found: 83\n";
        return 0;
    }

    std::ifstream fixture(argv[2], std::ios::binary);
    if (!fixture.is_open()) return 2;
    std::cout << fixture.rdbuf();
    return 0;
}

#ifndef _WIN32
int run_mock_cado(int argc, char ** argv) {
    if (argc < 3) return 2;
    char cwd[PATH_MAX];
    if (!getcwd(cwd, sizeof(cwd))) return 2;
    std::string base = cwd;
    const std::string mode = argv[2];
    if (mode == "resume" || mode == "resume-fail" || mode == "resume-ten" || mode == "resume-big") {
        if (argc != 4) return 2;
        mpz_class number = mpz_class("260938498861057") * mpz_class("588120598053661")
                * mpz_class("760926063870977") * mpz_class("773951836515617");
        const std::string dir = base + "/gnfs_" + number.get_str();
        const std::string version = mode == "resume-ten" ? "10"
                : mode == "resume-big" ? "184467440737095516160" : "0";
        if (std::string(argv[3]) != dir + "/custom name.parameters_snapshot." + version ||
                read_file(argv[3]) != "snapshot") return 2;
        if (mode == "resume-fail") return 2;
        return write_file(dir + "/arbitrary.log",
                "Info:Square Root: Factors: 260938498861057 588120598053661 "
                "760926063870977 773951836515617\n") ? 0 : 2;
    }
    if (argc != 5 || std::string(argv[4]).find("workdir=") != 0) return 2;
    if (mode == "cached") base = base.substr(0, base.find_last_of('/'));
    const std::string dir = base + "/gnfs_" + argv[3];
    if (std::string(argv[4]) != "workdir=" + dir) return 2;
    if (mode == "missing") return 0;
    if (mode == "failure") return 2;
    if (mode == "no-factor") {
        return write_file(dir + "/arbitrary.log", "CADO progress\n") &&
                write_file(dir + "/custom name.parameters_snapshot.3", "snapshot") ? 0 : 2;
    }
    if (mode == "success") {
        if (mkdir((dir + "/nested").c_str(), 0700) != 0 ||
                !write_file(dir + "/nested/state", "temporary") ||
                symlink("..", (dir + "/outside_link").c_str()) != 0) return 2;
    }
    std::ofstream log((dir + "/arbitrary.log").c_str());
    log << "PID3077815 2026-12-12 23:56:17,656 Info:Square Root: Factors: ";
    if (mode == "unsplit") log << argv[3];
    else log << "260938498861057 588120598053661 760926063870977 773951836515617";
    if (mode == "invalid") log << " invalid";
    log << '\n';
    log.close();
    if (!log) return 2;
    if (mode == "multiple") {
        std::ofstream other((dir + "/other.log").c_str());
        if (!other) return 2;
    }
    return mode == "failure-with-factor" ? 2 : 0;
}
#endif

int main(int argc, char ** argv) {
    if (argc > 1 && std::string(argv[1]) == "--mock-ecm") {
        return run_mock_ecm(argc, argv);
    }
#ifndef _WIN32
    if (argc > 1 && std::string(argv[1]) == "--mock-cado") {
        return run_mock_cado(argc, argv);
    }
#endif
    if (argc != 2) {
        std::cerr << "Expected the test fixture directory as the sole argument\n";
        return 2;
    }
    fixture_directory = argv[1];
    test_executable = argv[0];
    clean_test_files();
    cfg.log_file = "aliqueit.log";
    test_misc_helpers();
    test_misc_file_helpers();
    test_config_defaults();
    test_config_file();
    test_sequence_state();
    test_factor_helpers();
    test_ecm_autoinc();
#ifndef _WIN32
    test_gnfs();
    test_factor_checkpoint();
    test_state_cli();
#endif
    test_log_parsers_and_polynomial_conversion();
    clean_test_files();

    std::cout << checks - failures << '/' << checks << " checks passed\n";
    return failures == 0 ? 0 : 1;
}
