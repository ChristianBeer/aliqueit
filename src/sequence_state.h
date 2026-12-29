#ifndef ALIQUEIT_SEQUENCE_STATE_H
#define ALIQUEIT_SEQUENCE_STATE_H

#include <map>
#include <string>

struct sequence_options {
    bool use_yafu;
    int max_ecm_level;
    int max_cofactor;
    int max_digits;
    bool both_limits;
    bool require_driver;
    int no_driver_extra;

    sequence_options();
};

struct sequence_state {
    int starting_index;
    int submission_index;
    sequence_options options;
    std::map<std::string, std::string> unknown_attributes;

    sequence_state();
    bool load(const std::string &path, bool &exists);
    bool save(const std::string &path) const;
};

bool parse_state_integer(const std::string &text, int &value);

#endif
