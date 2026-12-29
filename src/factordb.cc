#include "factordb.h"
#include "sequence_state.h"

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cctype>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <fcntl.h>
#include <sys/stat.h>
#include <curl/curl.h>
#include <nlohmann/json.hpp>

#ifdef _WIN32
#ifdef min
#undef min
#endif
#ifdef max
#undef max
#endif
#if !defined(NOMINMAX)
#define NOMINMAX
#endif
#include <windows.h>
#include <io.h>
#include <process.h>
#else
#include <unistd.h>
#endif

using nlohmann::json;

namespace {

const char *const endpoint = "https://factordb.com/rpc";
const size_t max_response_size = 64 * 1024 * 1024;

struct api_error : std::runtime_error {
    explicit api_error(const std::string &message) : std::runtime_error(message) {}
};

struct request_error : api_error {
    explicit request_error(const std::string &message) : api_error(message) {}
};

struct response_buffer {
    std::string body;
    long retry_after;
    response_buffer() : retry_after(0) {}
};

size_t receive_body(char *data, size_t size, size_t count, void *context) {
    response_buffer *buffer = static_cast<response_buffer *>(context);
    if (size && count > (max_response_size - buffer->body.size()) / size) return 0;
    size_t bytes = size * count;
    buffer->body.append(data, bytes);
    return bytes;
}

size_t receive_header(char *data, size_t size, size_t count, void *context) {
    if (size && count > static_cast<size_t>(-1) / size) return 0;
    size_t bytes = size * count;
    std::string header(data, bytes);
    const std::string prefix = "retry-after:";
    if (header.size() >= prefix.size()) {
        std::string key = header.substr(0, prefix.size());
        std::transform(key.begin(), key.end(), key.begin(),
                [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
        if (key == prefix) {
            std::string value = header.substr(prefix.size());
            char *end = NULL;
            errno = 0;
            long seconds = std::strtol(value.c_str(), &end, 10);
            if (end != value.c_str() && errno == 0 && seconds > 0) {
                static_cast<response_buffer *>(context)->retry_after = seconds;
            } else {
                time_t date = curl_getdate(value.c_str(), NULL);
                time_t now = std::time(NULL);
                if (date != static_cast<time_t>(-1) && date > now) {
                    double delay = difftime(date, now);
                    static_cast<response_buffer *>(context)->retry_after =
                            delay >= static_cast<double>(LONG_MAX) ? LONG_MAX : static_cast<long>(delay);
                }
            }
        }
    }
    return bytes;
}

int curl_progress(void *context, curl_off_t, curl_off_t, curl_off_t, curl_off_t) {
    std::function<bool()> *cancelled = static_cast<std::function<bool()> *>(context);
    return *cancelled && (*cancelled)() ? 1 : 0;
}

bool curl_transport(const std::string &body, const std::string &agent,
        const std::string &token, factordb_http_response &response, std::string &error,
        std::function<bool()> cancelled) {
    static const CURLcode initialization = curl_global_init(CURL_GLOBAL_DEFAULT);
    if (initialization != CURLE_OK) {
        error = std::string("cannot initialize libcurl: ") + curl_easy_strerror(initialization);
        return false;
    }
    CURL *curl = curl_easy_init();
    if (!curl) {
        error = "cannot initialize libcurl";
        return false;
    }
    struct curl_slist *headers = NULL;
    headers = curl_slist_append(headers, "Content-Type: application/json");
    if (!headers) {
        curl_easy_cleanup(curl);
        error = "cannot allocate HTTP headers";
        return false;
    }
    if (!token.empty()) {
        std::string token_header = "X-Fdb-User-Token: " + token;
        struct curl_slist *updated = curl_slist_append(headers, token_header.c_str());
        if (!updated) {
            curl_slist_free_all(headers);
            curl_easy_cleanup(curl);
            error = "cannot allocate HTTP headers";
            return false;
        }
        headers = updated;
    }
    response_buffer buffer;
    CURLcode code = CURLE_OK;
#define SET_CURL_OPTION(option, value) \
    if (code == CURLE_OK) code = curl_easy_setopt(curl, option, value)
    SET_CURL_OPTION(CURLOPT_URL, endpoint);
    SET_CURL_OPTION(CURLOPT_HTTPHEADER, headers);
    SET_CURL_OPTION(CURLOPT_USERAGENT, agent.c_str());
    SET_CURL_OPTION(CURLOPT_POSTFIELDS, body.c_str());
    SET_CURL_OPTION(CURLOPT_POSTFIELDSIZE, static_cast<long>(body.size()));
    SET_CURL_OPTION(CURLOPT_WRITEFUNCTION, receive_body);
    SET_CURL_OPTION(CURLOPT_WRITEDATA, &buffer);
    SET_CURL_OPTION(CURLOPT_HEADERFUNCTION, receive_header);
    SET_CURL_OPTION(CURLOPT_HEADERDATA, &buffer);
    SET_CURL_OPTION(CURLOPT_CONNECTTIMEOUT, 10L);
    SET_CURL_OPTION(CURLOPT_TIMEOUT, 70L);
    SET_CURL_OPTION(CURLOPT_NOSIGNAL, 1L);
    if (cancelled) {
        SET_CURL_OPTION(CURLOPT_NOPROGRESS, 0L);
        SET_CURL_OPTION(CURLOPT_XFERINFOFUNCTION, curl_progress);
        SET_CURL_OPTION(CURLOPT_XFERINFODATA, &cancelled);
    }
#undef SET_CURL_OPTION
    if (code == CURLE_OK) code = curl_easy_perform(curl);
    if (code == CURLE_OK) code = curl_easy_getinfo(curl, CURLINFO_RESPONSE_CODE, &response.status);
    response.body.swap(buffer.body);
    response.retry_after = buffer.retry_after;
    if (code != CURLE_OK) error = std::string("HTTP request failed: ") + curl_easy_strerror(code);
    curl_slist_free_all(headers);
    curl_easy_cleanup(curl);
    return code == CURLE_OK;
}

bool decimal(const std::string &text) {
    return !text.empty() && text.find_first_not_of("0123456789") == std::string::npos;
}

mpz_class decimal_number(const std::string &text) {
    if (!decimal(text)) throw api_error("expected a decimal number");
    mpz_class number;
    if (number.set_str(text, 10) != 0) throw api_error("invalid decimal number");
    return number;
}

int json_index(const json &value) {
    if (!value.is_number_integer()) throw api_error("invalid sequence index");
    long long n = value.get<long long>();
    if (n < 0 || n > INT_MAX) throw api_error("sequence index out of range");
    return static_cast<int>(n);
}

json factor_id(const json &factor) {
    if (!factor.contains("fid")) throw api_error("factor has no FDB ID");
    json id = factor["fid"];
    if (id.is_string()) {
        std::string text = id.get<std::string>();
        if (!decimal(text)) throw api_error("invalid FDB factor ID");
        id = json::parse(text);
    }
    if ((!id.is_number_unsigned() && !id.is_number_integer()) ||
            (id.is_number_integer() && !id.is_number_unsigned() && id.get<long long>() < 0))
        throw api_error("invalid FDB factor ID");
    return id;
}

struct remote_factor {
    mpz_class value;
    int exponent;
};

bool install_new_file(const std::string &path, const std::string &contents, std::string &error) {
    std::string temporary;
    int fd = -1;
    for (int attempt = 0; attempt < 100; ++attempt) {
        std::ostringstream name;
#ifdef _WIN32
        name << path << ".tmp." << _getpid() << "." << attempt;
        temporary = name.str();
        fd = _open(temporary.c_str(), _O_WRONLY | _O_CREAT | _O_EXCL | _O_BINARY,
                _S_IREAD | _S_IWRITE);
#else
        name << path << ".tmp." << getpid() << "." << attempt;
        temporary = name.str();
        fd = open(temporary.c_str(), O_WRONLY | O_CREAT | O_EXCL, 0666);
#endif
        if (fd >= 0 || errno != EEXIST) break;
    }
    if (fd < 0) {
        error = "cannot create temporary ELF: " + std::string(std::strerror(errno));
        return false;
    }
#ifdef _WIN32
    FILE *file = _fdopen(fd, "wb");
#else
    FILE *file = fdopen(fd, "wb");
#endif
    if (!file) {
#ifdef _WIN32
        _close(fd);
#else
        close(fd);
#endif
        std::remove(temporary.c_str());
        error = "cannot open temporary ELF";
        return false;
    }
    bool written = std::fwrite(contents.data(), 1, contents.size(), file) == contents.size();
    if (std::fclose(file) != 0) written = false;
    if (!written) {
        std::remove(temporary.c_str());
        error = "cannot write temporary ELF";
        return false;
    }
#ifdef _WIN32
    bool installed = MoveFileExA(temporary.c_str(), path.c_str(), MOVEFILE_WRITE_THROUGH) != 0;
    if (!installed) {
        std::ostringstream message;
        message << "cannot install ELF (Windows error " << GetLastError() << ")";
        error = message.str();
    }
#else
    bool installed = link(temporary.c_str(), path.c_str()) == 0;
    if (!installed) error = "cannot install ELF: " + std::string(std::strerror(errno));
#endif
    std::remove(temporary.c_str());
    return installed;
}

} // namespace

struct factordb_client::implementation {
    std::string token;
    std::string agent;
    factordb_transport transport;
    bool mock_transport;
    long next_id;
    long backoff;
    std::chrono::steady_clock::time_point retry_at;
    std::chrono::steady_clock::time_point last_request;

    implementation(const std::string &token_value, const std::string &version,
            const factordb_transport &supplied, const std::function<bool()> &cancelled)
        : token(token_value), agent("Aliqueit/" + version),
          transport(supplied ? supplied : factordb_transport(
                  [cancelled](const std::string &body, const std::string &user_agent,
                          const std::string &user_token, factordb_http_response &response,
                          std::string &error) {
                      return curl_transport(body, user_agent, user_token, response, error, cancelled);
                  })),
          mock_transport(static_cast<bool>(supplied)), next_id(0), backoff(60),
          retry_at(std::chrono::steady_clock::time_point::min()),
          last_request(std::chrono::steady_clock::time_point::min()) {}

    json call(const std::string &method, const json &params) {
        if (token.find_first_of("\r\n") != std::string::npos)
            throw request_error("FactorDB token contains a line break");
        std::chrono::steady_clock::time_point now = std::chrono::steady_clock::now();
        if (now < retry_at) throw request_error("FactorDB requests are temporarily deferred");
        if (!mock_transport && last_request != std::chrono::steady_clock::time_point::min()) {
            std::chrono::milliseconds elapsed =
                    std::chrono::duration_cast<std::chrono::milliseconds>(now - last_request);
            if (elapsed.count() < 350) std::this_thread::sleep_for(std::chrono::milliseconds(350) - elapsed);
        }
        json request = {{"jsonrpc", "2.0"}, {"id", ++next_id},
                {"method", method}, {"params", params}};
        factordb_http_response response;
        std::string error;
        last_request = std::chrono::steady_clock::now();
        if (!transport(request.dump(), agent, token, response, error)) {
            retry_at = last_request + std::chrono::seconds(backoff);
            backoff = std::min(backoff * 2, 3600L);
            throw request_error(error);
        }
        if (response.status == 429) {
            const long long remaining = std::chrono::duration_cast<std::chrono::seconds>(
                    std::chrono::steady_clock::time_point::max() - last_request).count();
            long long delay = std::min(remaining,
                    static_cast<long long>(std::max(1800L, response.retry_after)));
            retry_at = last_request + std::chrono::seconds(delay);
            backoff = 3600;
            throw request_error("FactorDB rate limit reached; requests deferred");
        }
        if (response.status < 200 || response.status >= 300) {
            retry_at = last_request + std::chrono::seconds(backoff);
            backoff = std::min(backoff * 2, 3600L);
            std::ostringstream message;
            message << "FactorDB returned HTTP " << response.status;
            throw request_error(message.str());
        }
        json result;
        try {
            result = json::parse(response.body);
        } catch (const json::exception &exception) {
            retry_at = last_request + std::chrono::seconds(backoff);
            backoff = std::min(backoff * 2, 3600L);
            throw request_error(std::string("invalid FactorDB JSON: ") + exception.what());
        }
        if (!result.is_object() || !result.contains("jsonrpc") ||
                !result["jsonrpc"].is_string() || result["jsonrpc"] != "2.0" ||
                !result.contains("id") || result["id"] != next_id) {
            retry_at = last_request + std::chrono::seconds(backoff);
            backoff = std::min(backoff * 2, 3600L);
            throw request_error("invalid FactorDB JSON-RPC response");
        }
        if (result.contains("error")) {
            retry_at = last_request + std::chrono::seconds(backoff);
            backoff = std::min(backoff * 2, 3600L);
            throw request_error("FactorDB returned a JSON-RPC error");
        }
        if (!result.contains("result") || !result["result"].is_object()) {
            retry_at = last_request + std::chrono::seconds(backoff);
            backoff = std::min(backoff * 2, 3600L);
            throw request_error("FactorDB response has no result");
        }
        backoff = 60;
        return result["result"];
    }

    void factors(const json &items, std::vector<remote_factor> &output,
            std::set<std::string> &visited, int depth) {
        if (!items.is_array() || depth > 64) throw api_error("invalid factor list");
        for (size_t i = 0; i < items.size(); ++i) {
            const json &item = items[i];
            if (!item.is_object() || !item.contains("base") || !item["base"].is_string() ||
                    !item.contains("exponent") || !item["exponent"].is_number_integer() ||
                    !item.contains("digits") || !item["digits"].is_number_integer() ||
                    !item.contains("status") || !item["status"].is_string())
                throw api_error("invalid factor entry");
            int exponent = json_index(item["exponent"]);
            int digits = json_index(item["digits"]);
            if (exponent < 1 || digits < 1) throw api_error("invalid factor exponent or size");
            std::string status = item["status"].get<std::string>();
            std::string base = item["base"].get<std::string>();
            if (status == "X") {
                json id = factor_id(item);
                std::string key = id.dump();
                if (!visited.insert(key).second) throw api_error("cyclic FDB factor expansion");
                json result = call("get_factors", {{"target", {{"id", id}}}});
                std::vector<remote_factor> children;
                factors(result.at("factors"), children, visited, depth + 1);
                visited.erase(key);
                for (size_t j = 0; j < children.size(); ++j) {
                    if (children[j].exponent > INT_MAX / exponent)
                        throw api_error("factor exponent out of range");
                    children[j].exponent *= exponent;
                    output.push_back(children[j]);
                }
                continue;
            }
            if (static_cast<int>(base.size()) != digits) {
                json id = factor_id(item);
                json result = call("get_number", {{"target", {{"id", id}}}, {"decimal", true}});
                if (!result.contains("decimal") || !result["decimal"].is_string())
                    throw api_error("FDB did not return the full factor");
                base = result["decimal"].get<std::string>();
                if (static_cast<int>(base.size()) != digits)
                    throw api_error("FDB returned a truncated factor");
            }
            remote_factor parsed = {decimal_number(base), exponent};
            if (parsed.value <= 1) throw api_error("invalid factor");
            output.push_back(parsed);
        }
    }
};

factordb_client::factordb_client(const std::string &token, const std::string &version,
        const factordb_transport &transport, const std::function<bool()> &cancelled)
    : impl(new implementation(token, version, transport, cancelled)) {}

factordb_client::~factordb_client() {}

bool factordb_client::import_sequence(const mpz_class &sequence, const std::string &path,
        std::string &error) {
    try {
        std::ostringstream elf;
        int next = 0;
        mpz_class expected = sequence;
        bool have_term = false;
        bool complete = false;
        for (;;) {
            json result = impl->call("get_sequence",
                    {{"start", {{"expr", sequence.get_str()}}}, {"from", next}, {"type", 1}});
            if (!result.contains("terms") || !result["terms"].is_array() || result["terms"].empty())
                throw api_error("FDB returned no usable sequence terms");
            const json &terms = result["terms"];
            for (size_t i = 0; i < terms.size(); ++i) {
                const json &term = terms[i];
                if (!term.is_object() || !term.contains("index") ||
                        json_index(term["index"]) != next || !term.contains("value") ||
                        !term["value"].is_string() || !term.contains("factors"))
                    throw api_error("invalid or discontinuous FDB sequence term");
                mpz_class value = decimal_number(term["value"].get<std::string>());
                if (value != expected || value <= 1)
                    throw api_error("FDB sequence value does not match the previous term");
                std::vector<remote_factor> remote;
                std::set<std::string> visited;
                impl->factors(term["factors"], remote, visited, 0);
                mpz_class all_product = 1, prime_product = 1, sigma = 1;
                std::set<mpz_class> unique;
                std::ostringstream factor_text;
                bool first = true;
                size_t bits = mpz_sizeinbase(value.get_mpz_t(), 2);
                for (size_t j = 0; j < remote.size(); ++j) {
                    if (static_cast<size_t>(remote[j].exponent) > bits ||
                            !unique.insert(remote[j].value).second)
                        throw api_error("invalid or duplicate sequence factor");
                    mpz_class power;
                    mpz_pow_ui(power.get_mpz_t(), remote[j].value.get_mpz_t(),
                            static_cast<unsigned long>(remote[j].exponent));
                    all_product *= power;
                    if (all_product > value || !mpz_divisible_p(value.get_mpz_t(), all_product.get_mpz_t()))
                        throw api_error("FDB factors do not divide the sequence term");
                    if (!mpz_probab_prime_p(remote[j].value.get_mpz_t(), 25)) continue;
                    prime_product *= power;
                    sigma *= (power * remote[j].value - 1) / (remote[j].value - 1);
                    if (!first) factor_text << " * ";
                    factor_text << remote[j].value.get_str();
                    if (remote[j].exponent > 1) factor_text << "^" << remote[j].exponent;
                    first = false;
                }
                complete = prime_product == value;
                if (term.contains("factored") && term["factored"].is_boolean() &&
                        term["factored"].get<bool>() && !complete)
                    throw api_error("FDB claims a complete term but factors are incomplete");
                elf << next << " .\t " << value.get_str() << " = " << factor_text.str() << '\n';
                have_term = true;
                if (!complete) break;
                expected = sigma - value;
                if (next == INT_MAX) throw api_error("sequence index out of range");
                ++next;
                if (expected == 1) break;
            }
            if (!complete || expected == 1) break;
            bool partial = result.value("partial", false);
            if (result.contains("length") && result["length"].is_number_integer() &&
                    json_index(result["length"]) > next) partial = true;
            if (!partial) break;
        }
        if (!have_term) throw api_error("FDB returned no usable sequence");
        return install_new_file(path, elf.str(), error);
    } catch (const json::exception &exception) {
        error = std::string("invalid FactorDB response: ") + exception.what();
    } catch (const api_error &exception) {
        error = exception.what();
    }
    return false;
}

bool factordb_client::lookup(const mpz_class &sequence, int index, const mpz_class &term,
        const mpz_class &cofactor, unsigned int sequence_view_digits,
        std::vector<mpz_class> &output, std::string &error) {
    try {
        std::vector<remote_factor> remote;
        std::set<std::string> visited;
        bool have_factors = false;
        bool from_view = false;
        if (term.get_str().size() < sequence_view_digits) {
            json result = impl->call("sequence_view",
                    {{"start", {{"expr", sequence.get_str()}}}, {"type", 1},
                     {"part", "range"}, {"fr", index}, {"extend", true}});
            if (result.contains("get") && result["get"].is_object() &&
                    result["get"].contains("terms") && result["get"]["terms"].is_array()) {
                const json &terms = result["get"]["terms"];
                for (size_t i = 0; i < terms.size(); ++i) {
                    const json &entry = terms[i];
                    if (!entry.is_object() || !entry.contains("index") ||
                            !entry["index"].is_number_integer() || json_index(entry["index"]) != index ||
                            !entry.contains("value") || !entry["value"].is_string() ||
                            entry["value"].get<std::string>() != term.get_str() ||
                            !entry.contains("factors")) continue;
                    try {
                        impl->factors(entry["factors"], remote, visited, 0);
                        for (size_t j = 0; j < remote.size(); ++j) {
                            if (!mpz_divisible_p(term.get_mpz_t(), remote[j].value.get_mpz_t()))
                                throw api_error("factor does not divide the sequence term");
                            if (remote[j].value < cofactor &&
                                    mpz_divisible_p(cofactor.get_mpz_t(), remote[j].value.get_mpz_t()))
                                have_factors = true;
                        }
                    } catch (const request_error &) {
                        throw;
                    } catch (const api_error &exception) {
                        std::cerr << "WARNING: unusable FactorDB sequence view: "
                                << exception.what() << std::endl;
                        have_factors = false;
                        visited.clear();
                    } catch (const json::exception &exception) {
                        std::cerr << "WARNING: unusable FactorDB sequence view: "
                                << exception.what() << std::endl;
                        have_factors = false;
                        visited.clear();
                    }
                    from_view = have_factors;
                    break;
                }
            }
        }
        if (!have_factors) {
            remote.clear();
            json result = impl->call("get_factors", {{"target", {{"expr", cofactor.get_str()}}}});
            impl->factors(result.at("factors"), remote, visited, 0);
        }
        std::vector<mpz_class> primes, composites;
        for (size_t i = 0; i < remote.size(); ++i) {
            const mpz_class &factor = remote[i].value;
            if (!from_view && !mpz_divisible_p(cofactor.get_mpz_t(), factor.get_mpz_t()))
                throw api_error("FactorDB factor does not divide the cofactor");
            if (factor <= 1 || factor >= cofactor ||
                    !mpz_divisible_p(cofactor.get_mpz_t(), factor.get_mpz_t())) continue;
            std::vector<mpz_class> &destination =
                    mpz_probab_prime_p(factor.get_mpz_t(), 25) ? primes : composites;
            if (std::find(destination.begin(), destination.end(), factor) == destination.end())
                destination.push_back(factor);
        }
        output.insert(output.end(), primes.begin(), primes.end());
        output.insert(output.end(), composites.begin(), composites.end());
        return true;
    } catch (const json::exception &exception) {
        error = std::string("invalid FactorDB response: ") + exception.what();
    } catch (const api_error &exception) {
        error = exception.what();
    }
    return false;
}

bool factordb_client::report(const mpz_class &number, const std::vector<mpz_class> &factors,
        std::string &error) {
    try {
        json list = json::array();
        for (size_t i = 0; i < factors.size(); ++i) {
            if (factors[i] <= 1 || factors[i] >= number ||
                    !mpz_divisible_p(number.get_mpz_t(), factors[i].get_mpz_t()))
                throw api_error("invalid factor for FDB submission");
            list.push_back(factors[i].get_str());
        }
        if (list.empty()) throw api_error("no nontrivial factors to submit");
        json result = impl->call("report_factors", {{"target", {{"expr", number.get_str()}}},
                {"factors", list}, {"credit", !impl->token.empty()}});
        if (!result.contains("id") || !result["id"].is_object() ||
                !result.contains("status") || !result["status"].is_string())
            throw api_error("FactorDB did not confirm the submission");
        return true;
    } catch (const json::exception &exception) {
        error = std::string("invalid FactorDB response: ") + exception.what();
    } catch (const api_error &exception) {
        error = exception.what();
    }
    return false;
}

namespace {

struct elf_entry {
    int index;
    mpz_class number;
    std::vector<mpz_class> factors;
};

bool parse_elf_entry(const std::string &line, elf_entry &entry, std::string &error) {
    std::istringstream input(line);
    std::string index, dot, number, equals, token;
    if (!(input >> index >> dot >> number >> equals) || dot != "." || equals != "=" ||
            !parse_state_integer(index, entry.index) || !decimal(number)) {
        error = "invalid ELF line";
        return false;
    }
    entry.number = decimal_number(number);
    if (entry.number <= 1) {
        error = "invalid ELF number";
        return false;
    }
    mpz_class product = 1;
    bool expect_factor = true;
    bool saw_factor = false;
    while (input >> token) {
        if (!expect_factor) {
            if (token != "*") {
                error = "invalid ELF factor separator";
                return false;
            }
            expect_factor = true;
            continue;
        }
        size_t split = token.find('^');
        std::string base = token.substr(0, split);
        int exponent = 1;
        if (!decimal(base) || (split != std::string::npos &&
                (!parse_state_integer(token.substr(split + 1), exponent) || exponent < 1))) {
            error = "invalid ELF factor";
            return false;
        }
        mpz_class factor = decimal_number(base);
        if (factor <= 1 || static_cast<size_t>(exponent) > mpz_sizeinbase(entry.number.get_mpz_t(), 2)) {
            error = "invalid ELF factor";
            return false;
        }
        mpz_class power;
        mpz_pow_ui(power.get_mpz_t(), factor.get_mpz_t(), static_cast<unsigned long>(exponent));
        product *= power;
        if (product > entry.number || !mpz_divisible_p(entry.number.get_mpz_t(), product.get_mpz_t())) {
            error = "ELF factors do not divide the term";
            return false;
        }
        if (factor < entry.number) entry.factors.push_back(factor);
        expect_factor = false;
        saw_factor = true;
    }
    if (expect_factor && saw_factor) {
        error = "incomplete ELF factor list";
        return false;
    }
    return true;
}

} // namespace

bool factordb_submit_elf(factordb_client &client, const std::string &elf_path,
        const std::string &state_path, int start, std::string &error) {
    std::ifstream input(elf_path.c_str());
    if (!input.is_open()) {
        error = "cannot open ELF file: " + elf_path;
        return false;
    }
    std::vector<elf_entry> entries;
    std::string line;
    try {
        while (std::getline(input, line)) {
            elf_entry entry;
            if (!parse_elf_entry(line, entry, error)) return false;
            if (!entries.empty() && entry.index <= entries.back().index) {
                error = "ELF indices are not strictly increasing";
                return false;
            }
            entries.push_back(entry);
        }
    } catch (const api_error &exception) {
        error = exception.what();
        return false;
    }
    if (input.bad() || entries.empty()) {
        error = "ELF is empty or could not be read";
        return false;
    }
    sequence_state state;
    bool exists = false;
    if (!state.load(state_path, exists)) {
        error = "cannot load sequence state";
        return false;
    }
    if (!exists && start == 0) {
        error = "sequence state is required for -s 0";
        return false;
    }
    if (!exists) state.starting_index = entries.back().index;
    int from = start == 0 ? state.submission_index : start;
    bool submitted = false;
    for (size_t i = 0; i < entries.size(); ++i) {
        if (entries[i].index < from) continue;
        if (entries[i].factors.empty()) {
            std::ostringstream message;
            message << "no nontrivial factors at ELF index " << entries[i].index;
            error = message.str();
            return false;
        }
        if (!client.report(entries[i].number, entries[i].factors, error)) return false;
        state.submission_index = entries[i].index;
        if (!state.save(state_path)) {
            error = "cannot save submission cursor";
            return false;
        }
        submitted = true;
    }
    if (!submitted) {
        error = "no ELF indices at or after the requested start";
        return false;
    }
    return true;
}
