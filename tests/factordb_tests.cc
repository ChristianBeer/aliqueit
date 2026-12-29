#include "factordb.h"
#include "sequence_state.h"
#include <nlohmann/json.hpp>

#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <sstream>

#ifndef _WIN32
#include <chrono>
#include <cstdlib>
#include <netinet/in.h>
#include <sys/socket.h>
#include <thread>
#include <unistd.h>
#endif

using nlohmann::json;

namespace {

int failures = 0;

void check(bool condition, const char *description) {
    std::cout << (condition ? "[PASS] " : "[FAIL] ") << description << '\n';
    if (!condition) ++failures;
}

bool write_file(const std::string &path, const std::string &contents) {
    std::ofstream output(path.c_str());
    output << contents;
    output.close();
    return static_cast<bool>(output);
}

std::string read_file(const std::string &path) {
    std::ifstream input(path.c_str());
    std::ostringstream contents;
    contents << input.rdbuf();
    return contents.str();
}

json factor(const char *base, int exponent = 1, const char *status = "P") {
    return {{"base", base}, {"exponent", exponent}, {"digits", std::strlen(base)},
            {"status", status}};
}

struct mock_api {
    std::vector<json> requests;
    std::function<json(const json &)> respond;
    std::string agent;
    std::string token;
    long status;
    bool network_error;

    mock_api() : status(200), network_error(false) {}

    factordb_transport transport() {
        return [this](const std::string &body, const std::string &user_agent,
                const std::string &user_token, factordb_http_response &response,
                std::string &error) {
            json request = json::parse(body);
            requests.push_back(request);
            agent = user_agent;
            token = user_token;
            if (network_error) {
                error = "simulated network error";
                return false;
            }
            response.status = status;
            response.retry_after = 120;
            response.body = json({{"jsonrpc", "2.0"}, {"id", request["id"]},
                    {"result", respond ? respond(request) : json::object()}}).dump();
            return true;
        };
    }
};

json confirmation() {
    return {{"id", {{"fid", 123}, {"kind", "stored"}}}, {"status", "FF"}};
}

void test_import() {
    const std::string path = "import.elf";
    std::remove(path.c_str());
    mock_api api;
    api.respond = [](const json &request) {
        int from = request["params"]["from"].get<int>();
        if (from == 0) {
            return json({{"length", 2}, {"terms", json::array({
                    {{"index", 0}, {"value", "12"}, {"factored", true},
                     {"factors", json::array({factor("2", 2), factor("3")})}}})}});
        }
        return json({{"length", 2}, {"terms", json::array({
                {{"index", 1}, {"value", "16"}, {"factored", false},
                 {"factors", json::array({factor("2", 2), factor("4", 1, "C")})}}})}});
    };
    factordb_client client("test-token", "v-test", api.transport());
    std::string error;
    check(client.import_sequence(12, path, error), "import complete and partial terms");
    check(read_file(path) == "0 .\t 12 = 2^2 * 3\n1 .\t 16 = 2^2\n",
            "import writes a resumable partial ELF");
    check(api.requests.size() == 2 && api.requests[1]["params"]["from"] == 1 &&
            api.agent == "Aliqueit/v-test" && api.token == "test-token",
            "import paginates and sends the versioned user agent and token");
    check(write_file(path, "existing\n") && !client.import_sequence(12, path, error) &&
            read_file(path) == "existing\n", "import never overwrites an existing ELF");
    std::remove(path.c_str());

    mock_api bad;
    bad.respond = [](const json &) {
        return json({{"terms", json::array({{{"index", 0}, {"value", "13"},
                {"factors", json::array({factor("13")})}}})}});
    };
    factordb_client bad_client("", "v-test", bad.transport());
    check(!bad_client.import_sequence(12, path, error) && !std::ifstream(path.c_str()).good(),
            "invalid import leaves no ELF");
}

void test_lookup() {
    std::string error;
    std::vector<mpz_class> found;
    const mpz_class small(std::string("77") + std::string(67, '0'));
    const mpz_class large(std::string("77") + std::string(68, '0'));
    mock_api api;
    api.respond = [small](const json &request) {
        if (request["method"] == "sequence_view")
            return json({{"get", {{"terms", json::array({{{"index", 5},
                    {"value", small.get_str()}, {"factors", json::array({
                            factor("2"), factor("7"), factor("11")})}}})}}}});
        return json({{"factors", json::array({factor("7"), factor("11")})}});
    };
    factordb_client client("", "v-test", api.transport());
    check(client.lookup(12, 5, small, 77, 70, found, error) &&
            found.size() == 2 && found[0] == 7 && found[1] == 11,
            "69-digit lookup uses valid sequence factors after local division");
    check(api.requests.size() == 1 && api.requests[0]["method"] == "sequence_view" &&
            api.requests[0]["params"]["fr"] == 5 && api.requests[0]["params"]["extend"] == true &&
            !api.requests[0]["params"].contains("to"), "sequence view requests the required range");
    found.clear();
    check(client.lookup(12, 5, large, 77, 70, found, error) &&
            api.requests.back()["method"] == "get_factors",
            "70-digit lookup uses get_factors");
    found.clear();
    check(client.lookup(12, 5, small, 77, 69, found, error) &&
            api.requests.back()["method"] == "get_factors",
            "lookup threshold is configurable");

    mock_api mismatch;
    mismatch.respond = [](const json &request) {
        if (request["method"] == "sequence_view")
            return json({{"get", {{"terms", json::array({{{"index", 5}, {"value", "99"},
                    {"factors", json::array({factor("3")})}}})}}}});
        return json({{"factors", json::array({factor("7"), factor("11")})}});
    };
    factordb_client mismatch_client("", "v-test", mismatch.transport());
    found.clear();
    check(mismatch_client.lookup(12, 5, 77, 77, 70, found, error) &&
            mismatch.requests.size() == 2 && found.size() == 2,
            "mismatched sequence view falls back to cofactor lookup");

    mock_api invalid_view;
    invalid_view.respond = [](const json &request) {
        if (request["method"] == "sequence_view")
            return json({{"get", {{"terms", json::array({{{"index", 5}, {"value", "77"},
                    {"factors", json::array({factor("13")})}}})}}}});
        return json({{"factors", json::array({factor("7"), factor("11")})}});
    };
    factordb_client invalid_view_client("", "v-test", invalid_view.transport());
    found.clear();
    check(invalid_view_client.lookup(12, 5, 77, 77, 70, found, error) &&
            invalid_view.requests.size() == 2 && found.size() == 2,
            "invalid sequence factors trigger a cofactor lookup");

    mock_api bad;
    bad.respond = [](const json &) {
        return json({{"factors", json::array({factor("13")})}});
    };
    factordb_client bad_client("", "v-test", bad.transport());
    found.clear();
    check(!bad_client.lookup(12, 5, 77, 77, 0, found, error) && found.empty(),
            "lookup rejects factors that do not divide the cofactor");

    mock_api limited;
    limited.status = 429;
    factordb_client limited_client("", "v-test", limited.transport());
    check(!limited_client.lookup(12, 5, 77, 77, 70, found, error) &&
            !limited_client.lookup(12, 5, 77, 77, 70, found, error) &&
            limited.requests.size() == 1, "rate limiting defers requests without fallback");

    mock_api disconnected;
    disconnected.network_error = true;
    factordb_client disconnected_client("", "v-test", disconnected.transport());
    check(!disconnected_client.lookup(12, 5, 77, 77, 70, found, error) &&
            disconnected.requests.size() == 1, "network errors do not trigger immediate fallback");

    mock_api preview;
    preview.respond = [](const json &request) {
        if (request["method"] == "get_number") {
            check(request["params"]["target"]["id"] == json::parse("1100000016448074496"),
                    "large factor IDs retain their exact value");
            return json({{"decimal", "11"}});
        }
        json abbreviated = factor("1");
        abbreviated["digits"] = 2;
        abbreviated["fid"] = json::parse("1100000016448074496");
        return json({{"factors", json::array({factor("7"), abbreviated})}});
    };
    factordb_client preview_client("", "v-test", preview.transport());
    found.clear();
    check(preview_client.lookup(12, 5, 77, 77, 0, found, error) &&
            found.size() == 2 && preview.requests.size() == 2,
            "abbreviated factors are retrieved by ID");

    mock_api expanded;
    expanded.respond = [](const json &request) {
        if (request["params"]["target"].contains("id"))
            return json({{"factors", json::array({factor("7"), factor("11")})}});
        json unexpanded = factor("77", 1, "X");
        unexpanded["fid"] = 42;
        return json({{"factors", json::array({unexpanded})}});
    };
    factordb_client expanded_client("", "v-test", expanded.transport());
    found.clear();
    check(expanded_client.lookup(12, 5, 77, 77, 0, found, error) &&
            found.size() == 2 && expanded.requests.size() == 2,
            "unexpanded factor trees are fetched by ID");
}

void test_reporting() {
    const std::string elf = "report.elf", state_path = "report.state";
    std::remove(state_path.c_str());
    check(write_file(elf, "0 . 12 = 2^2 * 3\n1 . 16 = 2^4\n"
            "2 . 15 = 3 * 5\n3 . 7 = 7\n"), "create reporting fixture");
    mock_api api;
    api.respond = [](const json &) { return confirmation(); };
    factordb_client client("", "v-test", api.transport());
    std::string error;
    check(!factordb_submit_elf(client, elf, state_path, 0, error) && api.requests.empty(),
            "submission from saved cursor requires state");
    check(!factordb_submit_elf(client, elf, state_path, 1, error) &&
            api.requests.size() == 2, "positive submission stops at a prime line");
    sequence_state state;
    bool exists = false;
    check(state.load(state_path, exists) && exists && state.starting_index == 3 &&
            state.submission_index == 2, "positive submission creates state and saves confirmed cursor");
    state.unknown_attributes["future"] = "retained";
    check(state.save(state_path), "save future state attribute");
    api.requests.clear();
    check(!factordb_submit_elf(client, elf, state_path, 0, error) &&
            api.requests.size() == 1 && api.requests[0]["params"]["target"]["expr"] == "15",
            "saved cursor is inclusive and stops before unreportable lines");
    check(state.load(state_path, exists) && state.unknown_attributes["future"] == "retained" &&
            state.submission_index == 2, "reporting preserves state attributes");

    state.submission_index = 0;
    check(state.save(state_path), "reset submission cursor");
    mock_api interrupted;
    interrupted.respond = [](const json &request) {
        return request["params"]["target"]["expr"] == "16" ? json::object() : confirmation();
    };
    factordb_client interrupted_client("", "v-test", interrupted.transport());
    check(!factordb_submit_elf(interrupted_client, elf, state_path, 0, error) &&
            interrupted.requests.size() == 2 && state.load(state_path, exists) &&
            state.submission_index == 0,
            "failed submission leaves the cursor on the last confirmed index");

    mock_api malformed;
    factordb_client malformed_client("", "v-test", malformed.transport());
    std::vector<mpz_class> factors(1, 3);
    check(!malformed_client.report(15, factors, error),
            "a result without report confirmation is not accepted");

    check(write_file(elf, "0 . 12 = 12 *\n") &&
            !factordb_submit_elf(client, elf, state_path, 1, error) &&
            error == "incomplete ELF factor list", "reject a trailing ELF separator");
    std::remove(elf.c_str());
    std::remove(state_path.c_str());
}

#ifndef _WIN32
void test_cancel_request() {
    int listener = socket(AF_INET, SOCK_STREAM, 0);
    if (listener < 0) {
        check(false, "create local proxy for cancellation test");
        return;
    }
    sockaddr_in address = {};
    address.sin_family = AF_INET;
    address.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    socklen_t address_size = sizeof(address);
    timeval timeout = {5, 0};
    if (bind(listener, reinterpret_cast<sockaddr *>(&address), sizeof(address)) != 0 ||
            listen(listener, 1) != 0 ||
            getsockname(listener, reinterpret_cast<sockaddr *>(&address), &address_size) != 0 ||
            setsockopt(listener, SOL_SOCKET, SO_RCVTIMEO, &timeout, sizeof(timeout)) != 0) {
        close(listener);
        check(false, "prepare local proxy for cancellation test");
        return;
    }
    std::ostringstream proxy;
    proxy << "http://127.0.0.1:" << ntohs(address.sin_port);
    setenv("HTTPS_PROXY", proxy.str().c_str(), 1);
    setenv("https_proxy", proxy.str().c_str(), 1);
    setenv("NO_PROXY", "", 1);
    setenv("no_proxy", "", 1);
    bool accepted = false;
    std::thread server([&]() {
        int connection = accept(listener, NULL, NULL);
        if (connection < 0) return;
        accepted = true;
        setsockopt(connection, SOL_SOCKET, SO_RCVTIMEO, &timeout, sizeof(timeout));
        char buffer[1024];
        while (recv(connection, buffer, sizeof(buffer), 0) > 0) {}
        close(connection);
    });
    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    factordb_client client("", "v-test", factordb_transport(), [start]() {
        return std::chrono::steady_clock::now() - start > std::chrono::milliseconds(200);
    });
    std::vector<mpz_class> factors;
    std::string error;
    bool result = client.lookup(12, 0, 77, 77, 0, factors, error);
    std::chrono::steady_clock::duration elapsed = std::chrono::steady_clock::now() - start;
    server.join();
    close(listener);
    check(accepted && !result && elapsed < std::chrono::seconds(4),
            "an in-flight HTTP request can be cancelled");
}
#endif

} // namespace

int main() {
    test_import();
    test_lookup();
    test_reporting();
#ifndef _WIN32
    test_cancel_request();
#endif
    return failures ? 1 : 0;
}
