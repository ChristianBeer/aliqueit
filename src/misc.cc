
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <ctime>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <vector>
#include <sys/stat.h>
#include "cfg.h"
#include "misc.h"

#if defined(WIN32)
#include <windows.h>
#include <direct.h>
#include <io.h>
#include <fcntl.h>
#else	//linux
#include <ftw.h>
#include <dirent.h>
#include <unistd.h>
#include <sys/time.h>
#include <sys/types.h>
#include <sys/resource.h>
#define _chdir chdir
#define _unlink unlink
#define _getcwd getcwd
#endif

using namespace std;


//changes the size of file <fname> to <size> by either truncating or expanding

void fchsize(string fname, long size) {
#if defined(WIN32)
    int fd;
    if (!(_sopen_s(&fd, fname.c_str(), _O_WRONLY, _SH_DENYNO, _S_IREAD | _S_IWRITE))) {
        _chsize(fd, size);
        _close(fd);
    }
#else	//LINUX
    truncate(fname.c_str(), size);
#endif
}

bool isblank(char c) {
    return c == ' ' || c == '\t' || c == '\n' || c == '\r';
}

//remove surrounding whitespace

string trim(string s) {
    size_t start, end;
    for (start = 0; s.size() > start && isblank(s[start]); ++start) {
    }
    for (end = s.size(); end > start && isblank(s[end - 1]); --end) {
    }
    return s.substr(start, end - start);
}

//make lowercase

string tolower(string s) {
    for (size_t j = 0; j < s.size(); ++j) {
        s[j] = tolower(s[j]);
    }
    return s;
}

string maketwodigit(int n) {
    return ( n < 10 ? "0" : "") +tostring(n);
}

//[Dec 12, 12:34:09] running check...
//returns "[Mon DD YYYY, HH:MM:SS]" string of date <timesecs> (returned from time()) or current time if timesecs == 0

string get_timestamp(time_t timesecs) {
    const char *months[] = {"", "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"};
    struct tm * t;
    time_t tt = timesecs;
    if (!tt) tt = time(0);
    //localtime_s( &t, &tt );
    t = localtime(&tt);
    stringstream ss;
    ++t->tm_mon;

    ss << "[" << months[t->tm_mon] << " " << (t->tm_mday < 10 ? "0" : "") << t->tm_mday << " " << (t->tm_year + 1900) << ", ";
    ss << maketwodigit(t->tm_hour) << ":" << maketwodigit(t->tm_min) << ":" << maketwodigit(t->tm_sec) << "]";
    return ss.str();
}

//prints a log msg to the log file, with timestamp

void log_msg(string msg, bool timestamp) {
    ofstream f(cfg.log_file.c_str(), ios::app);
    if (!f.is_open()) {
        cout << "WARNING: couldn't open log file for writing!" << endl;
        return;
    }
    if (timestamp) f << get_timestamp() << " ";
    f << msg;
    f.close();
}

//prints a msg to both the screen and the log file

void log_and_print(string msg) {
    cout << msg;
    while (msg.size() && msg[0] == '\n') {
        log_msg("\n", false);
        msg = msg.substr(1);
    }
    if (msg.size()) {
        log_msg(msg);
    }
}

//checks if a string consists of digits only

bool isnumber(string s) {
    for (size_t j = 0; j < s.size(); ++j) {
        if (s[j] < '0' || s[j] > '9') return false;
    }
    return true;
}

//converts 1000000 to 1e6

string scientify(int in) {
    string n = tostring(in);
    size_t o;
    for (o = n.size(); o > 0 && n[o - 1] == '0'; --o) {
    }
    if (o + 3 > n.size()) return n;
    return n.substr(0, o) + "e" + tostring(n.size() - o);
}

//appends the contents of file <src_fname> to file <dest_fname>
//it's not the fastest way, but at least the code's portable...

void append_file(string src_fname, string dest_fname) {
    ifstream fi(src_fname.c_str());
    if (!fi.is_open()) return;
    ofstream fo(dest_fname.c_str(), ios::app);
    if (fo.is_open()) {
        string line;
        while (getline(fi, line)) {
            fo << line << endl;
        }
        fo.close();
    }
    fi.close();
}

//sets process priority from 0 to 4 with 0 being idle and 4 being high.

void set_priority(int priority) {
#if defined(WIN32)
    unsigned int aprio[] = {IDLE_PRIORITY_CLASS, BELOW_NORMAL_PRIORITY_CLASS, NORMAL_PRIORITY_CLASS,
        ABOVE_NORMAL_PRIORITY_CLASS, HIGH_PRIORITY_CLASS};
    //unsigned int atprio[] = { THREAD_PRIORITY_IDLE, THREAD_PRIORITY_LOWEST, THREAD_PRIORITY_BELOW_NORMAL,
    //	THREAD_PRIORITY_NORMAL, THREAD_PRIORITY_ABOVE_NORMAL, THREAD_PRIORITY_HIGHEST };
    SetPriorityClass(GetCurrentProcess(), aprio[priority]);
    //SetThreadPriority( GetCurrentThread(), atprio[0] );
#else	//linux
    setpriority(PRIO_PROCESS, 0, 20 - 10 * priority);
#endif
}

//change current working directory

void cd(string new_dir) {
    _chdir(new_dir.c_str());
}

DirectoryStatus directory_status(const string &dir) {
    struct stat info;
    if (stat(dir.c_str(), &info) == 0) {
        if ((info.st_mode & S_IFMT) == S_IFDIR) return DIRECTORY_EXISTS;
        log_and_print("ERROR: path is not a directory: " + dir + "\n");
        return DIRECTORY_ERROR;
    }
    int error = errno;
    if (error == ENOENT) return DIRECTORY_MISSING;
    log_and_print("ERROR: cannot inspect directory: " + dir + ": " + strerror(error) + "\n");
    return DIRECTORY_ERROR;
}

bool ensure_directory(const string &dir) {
#if defined(_WIN32)
    if (_mkdir(dir.c_str()) == 0) return true;
#else
    if (mkdir(dir.c_str(), 0777) == 0) return true;
#endif
    int error = errno;
    if (error == EEXIST) {
        DirectoryStatus status = directory_status(dir);
        if (status == DIRECTORY_EXISTS) return true;
        if (status == DIRECTORY_ERROR) return false;
        error = ENOENT;
    }
    log_and_print("ERROR: cannot create directory: " + dir + ": " + strerror(error) + "\n");
    return false;
}

#if defined(_WIN32)
namespace {
bool remove_tree_entry(const string &path) {
    DWORD attributes = GetFileAttributesA(path.c_str());
    if (attributes == INVALID_FILE_ATTRIBUTES) {
        log_and_print("ERROR: cannot inspect " + path + ": Windows error " + tostring(GetLastError()) + "\n");
        return false;
    }
    if ((attributes & FILE_ATTRIBUTE_DIRECTORY) && !(attributes & FILE_ATTRIBUTE_REPARSE_POINT)) {
        WIN32_FIND_DATAA entry;
        HANDLE search = FindFirstFileA((path + "/*").c_str(), &entry);
        if (search == INVALID_HANDLE_VALUE) {
            log_and_print("ERROR: cannot read directory " + path + ": Windows error " + tostring(GetLastError()) + "\n");
            return false;
        }
        bool success = true;
        do {
            string name = entry.cFileName;
            if (name != "." && name != ".." && !remove_tree_entry(path + "/" + name)) {
                success = false;
                break;
            }
        } while (FindNextFileA(search, &entry));
        DWORD error = success ? GetLastError() : ERROR_SUCCESS;
        FindClose(search);
        if (!success) return false;
        if (error != ERROR_NO_MORE_FILES) {
            log_and_print("ERROR: cannot read directory " + path + ": Windows error " + tostring(error) + "\n");
            return false;
        }
    }
    BOOL removed = (attributes & FILE_ATTRIBUTE_DIRECTORY)
            ? RemoveDirectoryA(path.c_str()) : DeleteFileA(path.c_str());
    if (!removed) {
        log_and_print("ERROR: cannot remove " + path + ": Windows error " + tostring(GetLastError()) + "\n");
        return false;
    }
    return true;
}
}
#else
namespace {
int remove_tree_entry(const char *path, const struct stat *, int, struct FTW *) {
    if (remove(path) == 0) return 0;
    int error = errno;
    log_and_print("ERROR: cannot remove " + string(path) + ": " + strerror(error) + "\n");
    errno = error;
    return -1;
}
}
#endif

bool remove_directory_tree(const string &dir) {
#if defined(_WIN32)
    DWORD attributes = GetFileAttributesA(dir.c_str());
    if (attributes == INVALID_FILE_ATTRIBUTES || !(attributes & FILE_ATTRIBUTE_DIRECTORY) ||
            (attributes & FILE_ATTRIBUTE_REPARSE_POINT)) {
        log_and_print("ERROR: refusing to remove non-directory or linked directory: " + dir + "\n");
        return false;
    }
    return remove_tree_entry(dir);
#else
    struct stat info;
    if (lstat(dir.c_str(), &info) != 0) {
        log_and_print("ERROR: cannot inspect directory " + dir + ": " + strerror(errno) + "\n");
        return false;
    }
    if (!S_ISDIR(info.st_mode)) {
        log_and_print("ERROR: refusing to remove non-directory or linked directory: " + dir + "\n");
        return false;
    }
    if (nftw(dir.c_str(), remove_tree_entry, 32, FTW_DEPTH | FTW_PHYS | FTW_MOUNT) != 0) {
        log_and_print("ERROR: cannot remove directory tree: " + dir + "\n");
        return false;
    }
    return true;
#endif
}

//deletes a file

void delete_file(string file) {
    _unlink(file.c_str());
}

char tohex(int n) {
    return "0123456789abcdef"[n % 16];
}

//encodes special characters in a url string to %xx hex values

string urlencode(string in) {
    string s;
    for (size_t j = 0; j < in.size(); ++j) {
        if (isalnum(in[j])) {
            s += in[j];
        } else if (in[j] == ' ') {
            s += '+';
        } else {
            s += '%';
            s += tohex(in[j] / 16);
            s += tohex(in[j] % 16);
        }
    }
    return s;
}

string quote_path(const string &path) {
#ifdef _WIN32
    return "\"" + path + "\"";
#else
    string quoted = "'";
    for (size_t i = 0; i < path.size(); ++i)
        quoted += path[i] == '\'' ? "'\\''" : string(1, path[i]);
    return quoted + "'";
#endif
}

static bool matches_file_name(const string &name, const string &suffix, bool numbered) {
    if (!numbered) {
        if (name.size() < suffix.size()) return false;
#ifdef _WIN32
        return _stricmp(name.c_str() + name.size() - suffix.size(), suffix.c_str()) == 0;
#else
        return name.compare(name.size() - suffix.size(), suffix.size(), suffix) == 0;
#endif
    }
    size_t pos = name.rfind(suffix);
    if (pos == string::npos || pos == 0) return false;
    string number = name.substr(pos + suffix.size());
    return !number.empty() && isnumber(number);
}

bool find_matching_files(const string &dir, const string &suffix, bool numbered, vector<string> &matches) {
#ifdef _WIN32
    struct _finddata_t entry;
    intptr_t handle = _findfirst((dir + "/*").c_str(), &entry);
    if (handle != -1) {
        do {
            if (!(entry.attrib & _A_SUBDIR) && matches_file_name(entry.name, suffix, numbered))
                matches.push_back(dir + "/" + entry.name);
        } while (_findnext(handle, &entry) == 0);
        int read_error = errno;
        _findclose(handle);
        if (read_error != ENOENT) {
            log_and_print("ERROR: cannot read directory: " + string(strerror(read_error)) + "\n");
            return false;
        }
    } else if (errno != ENOENT) {
        log_and_print("ERROR: cannot read directory: " + string(strerror(errno)) + "\n");
        return false;
    }
#else
    DIR *directory = opendir(dir.c_str());
    if (!directory) {
        log_and_print("ERROR: cannot open directory: " + dir + "\n");
        return false;
    }
    struct stat info;
    errno = 0;
    struct dirent *entry;
    while ((entry = readdir(directory)) != NULL) {
        string name = entry->d_name;
        if (matches_file_name(name, suffix, numbered)) {
            string path = dir + "/" + name;
            if (stat(path.c_str(), &info) != 0) {
                int error = errno;
                closedir(directory);
                log_and_print("ERROR: cannot inspect file: " + path + ": " + strerror(error) + "\n");
                return false;
            }
            if (S_ISREG(info.st_mode)) matches.push_back(path);
        }
        errno = 0;
    }
    int read_error = errno;
    closedir(directory);
    if (read_error) {
        log_and_print("ERROR: cannot read directory: " + string(strerror(read_error)) + "\n");
        return false;
    }
#endif
    return true;
}

bool find_unique_file(const string &dir, const string &extension, string &filename) {
    vector<string> matches;
    if (!find_matching_files(dir, extension, false, matches)) return false;
    if (matches.size() != 1) {
        log_and_print("ERROR: expected one " + extension + " file in " + dir + ", found " + tostring(matches.size()) + "\n");
        return false;
    }
    filename = matches[0];
    return true;
}

bool find_latest_snapshot(const string &dir, string &filename) {
    const string marker = ".parameters_snapshot.";
    vector<string> matches;
    if (!find_matching_files(dir, marker, true, matches)) return false;
    string highest;
    bool ambiguous = false;
    for (size_t i = 0; i < matches.size(); ++i) {
        string number = matches[i].substr(matches[i].rfind(marker) + marker.size());
        size_t first_nonzero = number.find_first_not_of('0');
        number = first_nonzero == string::npos ? "0" : number.substr(first_nonzero);
        if (highest.empty() || number.size() > highest.size() ||
                (number.size() == highest.size() && number > highest)) {
            highest = number;
            filename = matches[i];
            ambiguous = false;
        } else if (number == highest) {
            ambiguous = true;
        }
    }
    if (highest.empty() || ambiguous) {
        log_and_print("ERROR: " + string(ambiguous ? "ambiguous highest" : "missing") +
                " CADO-NFS parameter snapshot in " + dir + "\n");
        return false;
    }
    return true;
}
