#include "sequence_state.h"
#include "misc.h"

#include <cerrno>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <fcntl.h>
#include <sys/stat.h>

#ifdef _WIN32
#include <windows.h>
#include <io.h>
#include <process.h>
#else
#include <unistd.h>
#endif

sequence_options::sequence_options()
    : use_yafu(false), max_ecm_level(0), max_cofactor(0), max_digits(0),
      both_limits(false), require_driver(false), no_driver_extra(0) {}

sequence_state::sequence_state() : starting_index(0), submission_index(0) {}

bool parse_state_integer(const std::string &text, int &value) {
    if (text.empty()) return false;
    for (size_t i = 0; i < text.size(); ++i) {
        if (text[i] < '0' || text[i] > '9') return false;
    }
    errno = 0;
    char *end = NULL;
    long parsed = std::strtol(text.c_str(), &end, 10);
    if (errno == ERANGE || *end != '\0' || parsed > INT_MAX) return false;
    value = static_cast<int>(parsed);
    return true;
}

namespace {

bool parse_bool(const std::string &text, bool &value) {
    if (text == "true") value = true;
    else if (text == "false") value = false;
    else return false;
    return true;
}

bool state_error(const std::string &path, const std::string &message) {
    std::cerr << "ERROR: state file " << path << ": " << message << std::endl;
    return false;
}

bool replace_file(const std::string &temporary, const std::string &path) {
#ifdef _WIN32
    if (MoveFileExA(temporary.c_str(), path.c_str(),
            MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH)) return true;
    std::cerr << "ERROR: cannot replace state file " << path
              << " (Windows error " << GetLastError() << ")" << std::endl;
#else
    if (std::rename(temporary.c_str(), path.c_str()) == 0) return true;
    std::cerr << "ERROR: cannot replace state file " << path << ": "
              << std::strerror(errno) << std::endl;
#endif
    return false;
}

} // namespace

bool sequence_state::load(const std::string &path, bool &exists) {
    errno = 0;
    std::fstream input(path.c_str(), std::ios::in | std::ios::out);
    if (!input.is_open()) {
        if (errno == ENOENT) {
            exists = false;
            return true;
        }
        return state_error(path, std::string("cannot open: ") + std::strerror(errno));
    }
    exists = true;
    sequence_state parsed;
    std::set<std::string> seen;
    std::string line;
    unsigned int line_number = 0;
    while (std::getline(input, line)) {
        ++line_number;
        line = trim(line);
        if (line.empty() || line[0] == '#') continue;
        size_t separator = line.find('=');
        if (separator == std::string::npos) {
            std::ostringstream message;
            message << "expected key=value on line " << line_number;
            return state_error(path, message.str());
        }
        std::string key = trim(line.substr(0, separator));
        std::string value = trim(line.substr(separator + 1));
        if (key.empty() || !seen.insert(key).second) {
            return state_error(path, "empty or duplicate key: " + key);
        }
        bool valid = true;
        if (key == "starting_index") valid = parse_state_integer(value, parsed.starting_index);
        else if (key == "submission_index") valid = parse_state_integer(value, parsed.submission_index);
        else if (key == "use_yafu") valid = parse_bool(value, parsed.options.use_yafu);
        else if (key == "max_ecm_level") valid = parse_state_integer(value, parsed.options.max_ecm_level);
        else if (key == "max_cofactor") valid = parse_state_integer(value, parsed.options.max_cofactor);
        else if (key == "max_digits") valid = parse_state_integer(value, parsed.options.max_digits);
        else if (key == "both_limits") valid = parse_bool(value, parsed.options.both_limits);
        else if (key == "require_driver") valid = parse_bool(value, parsed.options.require_driver);
        else if (key == "no_driver_extra") valid = parse_state_integer(value, parsed.options.no_driver_extra);
        else {
            parsed.unknown_attributes[key] = value;
            std::cerr << "WARNING: unknown state attribute " << key << " in " << path << std::endl;
        }
        if (!valid) return state_error(path, "invalid value for " + key + ": " + value);
    }
    if (input.bad()) return state_error(path, "cannot read");
    if (!seen.count("starting_index") || !seen.count("submission_index"))
        return state_error(path, "missing starting_index or submission_index");
    *this = parsed;
    return true;
}

bool sequence_state::save(const std::string &path) const {
#ifndef _WIN32
    struct stat previous;
    bool preserve_mode = stat(path.c_str(), &previous) == 0;
    if (!preserve_mode && errno != ENOENT)
        return state_error(path, std::string("cannot inspect: ") + std::strerror(errno));
#endif
    std::ostringstream contents;
    contents << "starting_index = " << starting_index << '\n'
             << "submission_index = " << submission_index << '\n'
             << "use_yafu = " << (options.use_yafu ? "true" : "false") << '\n'
             << "max_ecm_level = " << options.max_ecm_level << '\n'
             << "max_cofactor = " << options.max_cofactor << '\n'
             << "max_digits = " << options.max_digits << '\n'
             << "both_limits = " << (options.both_limits ? "true" : "false") << '\n'
             << "require_driver = " << (options.require_driver ? "true" : "false") << '\n'
             << "no_driver_extra = " << options.no_driver_extra << '\n';
    for (std::map<std::string, std::string>::const_iterator it = unknown_attributes.begin();
            it != unknown_attributes.end(); ++it) {
        contents << it->first << " = " << it->second << '\n';
    }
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
    if (fd < 0) return state_error(path, std::string("cannot create temporary file: ") + std::strerror(errno));
#ifndef _WIN32
    if (preserve_mode && fchmod(fd, previous.st_mode & 07777) != 0) {
        int error = errno;
        close(fd);
        std::remove(temporary.c_str());
        return state_error(path, std::string("cannot preserve permissions: ") + std::strerror(error));
    }
#endif
#ifdef _WIN32
    FILE *output = _fdopen(fd, "wb");
#else
    FILE *output = fdopen(fd, "wb");
#endif
    if (!output) {
        int error = errno;
#ifdef _WIN32
        _close(fd);
#else
        close(fd);
#endif
        std::remove(temporary.c_str());
        return state_error(path, std::string("cannot open temporary file: ") + std::strerror(error));
    }
    const std::string text = contents.str();
    bool written = std::fwrite(text.data(), 1, text.size(), output) == text.size();
    if (std::fclose(output) != 0) written = false;
    if (!written) {
        std::remove(temporary.c_str());
        return state_error(path, "cannot write temporary file");
    }
    if (!replace_file(temporary, path)) {
        std::remove(temporary.c_str());
        return false;
    }
    return true;
}
