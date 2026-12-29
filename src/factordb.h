#ifndef ALIQUEIT_FACTORDB_H
#define ALIQUEIT_FACTORDB_H

#include <functional>
#include <memory>
#include <string>
#include <vector>
#include <gmpxx.h>

struct factordb_http_response {
    long status;
    long retry_after;
    std::string body;
    factordb_http_response() : status(0), retry_after(0) {}
};

typedef std::function<bool(const std::string &, const std::string &,
        const std::string &, factordb_http_response &, std::string &)> factordb_transport;

class factordb_client {
public:
    factordb_client(const std::string &token, const std::string &version,
            const factordb_transport &transport = factordb_transport(),
            const std::function<bool()> &cancelled = std::function<bool()>());
    ~factordb_client();

    bool import_sequence(const mpz_class &sequence, const std::string &path, std::string &error);
    bool lookup(const mpz_class &sequence, int index, const mpz_class &term,
            const mpz_class &cofactor, unsigned int sequence_view_digits,
            std::vector<mpz_class> &factors, std::string &error);
    bool report(const mpz_class &number, const std::vector<mpz_class> &factors,
            std::string &error);

private:
    struct implementation;
    std::unique_ptr<implementation> impl;
    factordb_client(const factordb_client &);
    factordb_client &operator=(const factordb_client &);
};

bool factordb_submit_elf(factordb_client &client, const std::string &elf_path,
        const std::string &state_path, int start, std::string &error);

#endif
