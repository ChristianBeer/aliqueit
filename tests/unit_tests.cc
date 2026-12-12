#include <iostream>
#include <string>

#include "cfg.h"
#include "misc.h"

namespace {

int failures = 0;
int checks = 0;

void check(bool condition, const std::string& description) {
    ++checks;
    if (condition) {
        std::cout << "[PASS] " << description << '\n';
    } else {
        ++failures;
        std::cerr << "[FAIL] " << description << '\n';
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

} // namespace

int main() {
    test_misc_helpers();
    test_config_defaults();

    std::cout << checks - failures << '/' << checks << " checks passed\n";
    return failures == 0 ? 0 : 1;
}
