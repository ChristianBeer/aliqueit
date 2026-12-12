#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>
#include <vector>

#include "aliqueit.h"
#include "cfg.h"
#include "misc.h"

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
    "ggnfs.log",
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
    check(defaults.gnfs_cutoff == 99, "configuration defaults to GNFS cutoff 99");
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
            "-one -c 1 1\n"
            "-one -c 1 2\n"
            "-one -c 1 3\n"
            "-one -c 1 5\n";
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
    cfg.ecm_cmd = mock_ecm_command("3");
    factors.clear();
    const int factor_count = run_ecm_autoinc("8051", factors);
    const std::string expected_until_factor =
            "-one -c 1 1\n"
            "-one -c 1 2\n"
            "-one -c 1 3\n";
    check(factor_count == 1 && factors.size() == 1 && factors[0] == 83,
            "auto-increasing ECM returns the factor found during a run");
    check(read_file("mock_ecm_calls.txt") == expected_until_factor,
            "auto-increasing ECM stops after checking the run that finds a factor");
    check(read_file("unit_ecm_output.log").find("Factor found: 83") != std::string::npos,
            "auto-increasing ECM retains factor-found output in its temporary log");

    cfg = saved_cfg;
}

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
        {"ggnfs_factor_found.log", "ggnfs.log", "factor:", "factor:"},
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

int main(int argc, char ** argv) {
    if (argc > 1 && std::string(argv[1]) == "--mock-ecm") {
        return run_mock_ecm(argc, argv);
    }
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
    test_factor_helpers();
    test_ecm_autoinc();
    test_log_parsers_and_polynomial_conversion();
    clean_test_files();

    std::cout << checks - failures << '/' << checks << " checks passed\n";
    return failures == 0 ? 0 : 1;
}
