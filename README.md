# aliqueit
[![Build status](https://ci.appveyor.com/api/projects/status/blfr3d71p8br2njo/branch/master?svg=true)](https://ci.appveyor.com/project/ChristianBeer/aliqueit/branch/master)

A C++ program for computing and verifying aliquot sequences. Designed to be run autonomously.

The actual factoring is mostly done with external programs. Trial division and Pollard rho are done internally, P-1/P+1/ECM are done with GMP-ECM, QS is done with Msieve or YAFU, and GNFS is done with CADO-NFS. Aliqueit tries to minimise the time spent factoring by running different methods to different depths depending on the composite size, though you're better off just using the "-y" argument and letting YAFU handle all that nowadays.

The code can be compiled on Linux using GCC and on Windows using Visual Studio.
It requires GMP and libcurl development libraries. The bundled nlohmann/json
3.11.3 header is compiled into the program; its MIT license is in
`third_party/nlohmann/LICENSE.MIT`.

Author: Mikael Klasson
Orignal site: http://mklasson.com/aliquot.php

Currently maintained by: Christian Beer

## Building on Linux
For Debian or Ubuntu, install the compiler and development packages:

```sh
sudo apt install build-essential cmake libgmp-dev libcurl4-openssl-dev
cmake -S . -B build
cmake --build build
```

CMake 3.13 or newer finds GMP and libcurl from the system or `3rdParty/`.
The resulting `build/aliqueit` requires a compatible libcurl runtime with
HTTPS and certificate verification support. Without CMake, adjust the GMP
paths in `src/Makefile` if necessary and run `make -C src`; libcurl headers
and libraries must be in the compiler's normal search paths.

## Building on Windows
Install CMake 3.13 or newer and Visual Studio 2019 or newer with C++ support.
Obtain or build matching 64-bit GMP and libcurl libraries, headers, and their
dependencies, using the same architecture and build configuration as Aliqueit.
For example, GMP binaries are available from
[ShiftMediaProject](https://github.com/ShiftMediaProject/gmp/releases);
libcurl can be installed with vcpkg (`vcpkg install curl:x64-windows`).

Configure with the vcpkg toolchain if using vcpkg, and point GMP variables to
the actual header directory and import library:

```powershell
cmake -S . -B build -A x64 `
  "-DCMAKE_TOOLCHAIN_FILE=<vcpkg>/scripts/buildsystems/vcpkg.cmake" `
  "-DGMP_INCLUDE_DIR=<gmp>/include" "-DGMP_LIBRARY=<gmp>/lib/<gmp-import-library>"
cmake --build build --config Release
```

Replace the placeholders with local paths, or omit the toolchain argument when
using another libcurl installation discoverable by CMake. Supply the matching
GMP, libcurl, and dependent runtime DLLs alongside the executable or on PATH.
Use a TLS-enabled libcurl with a configured trusted certificate store or CA
bundle; the exact setup depends on how libcurl was built. Windows builds and
HTTPS connectivity have not been verified for this change.

## Running tests
CTest is enabled by default when configuring with CMake. From the repository root, configure the build, build the targets, and run the tests with:

```sh
cmake -S . -B testbuild
cmake --build testbuild
(cd testbuild && ctest --output-on-failure)
```

The unit tests include mocked FactorDB responses and a loopback-only HTTP
cancellation test; they do not require Internet access or external factoring
programs.

The optional POSIX interruption test uses Python 3.6 or newer and a mock
factoring program; it does not require the real factoring tools:

```sh
cmake -S . -B testbuild -DALIQUEIT_INTERRUPT_TESTS=ON
cmake --build testbuild --target aliqueit
(cd testbuild && ctest -L interrupt --output-on-failure)
```

The Linux GitHub Actions workflow also offers this test when started manually
with the `interrupt_test` option. It does not simulate terminal Ctrl+C.

## Interrupting a run
On POSIX systems, Ctrl+C interrupts the active external command's process group.
Aliqueit allows two seconds for graceful shutdown, then sends SIGTERM and,
after another second, SIGKILL before exiting with status 130. Forced
termination can prevent a factoring program from saving its checkpoint.
Processes that leave the group (for example by starting a new session) cannot
be controlled this way. Processes that outlive a normally completed command
are no longer supervised. Commands run in a separate process group, so a
command that reads directly from the controlling terminal may be suspended.
An interruption during a result-file write may leave
a complete or partial final line; normal ELF resume handling still applies.
Windows retains the existing command-launch behavior.

Known factors are saved throughout each sequence in
`<result_file_prefix><sequence>.ckp`, one factor per line. Factors are appended
using the system shell, skipping factors already in the file. At startup the
file is created if missing (the run stops if it is not writable), and duplicate
or non-numeric lines are removed. Matching factors are applied to the value being
resumed, primes before composites. If the checkpoint has no matching factors,
Aliqueit also checks the last 100 KiB of the log for the same value. Run only one
Aliqueit process per sequence at a time. On
Windows, checkpoint paths cannot contain `%` or `!` because the shell can
expand them.

## Sequence state

Normal sequence runs save a human-editable `key = value` file named
`<result_file_prefix><sequence>.state`. It records the index where this
installation first started the sequence and a separate submission index,
initially set to the same value. For an existing ELF, the starting index is
the first index resumed with this version; an earlier historical index cannot
be recovered. The starting index does not change on later runs, including
runs with `-i`; the submission index advances after confirmed FDB reports.

The options `-y`, `-m`, `-c`, `-d`, `-b`, and `-r` are saved and reused.
Options supplied on the command line replace their saved values. Use
`--reset-state-options` to clear all saved options; options supplied in the
same command then apply and are saved. Other options, including `-e`, `-f`,
`-q`, and `-p`, are not saved. A saved `-r 0` remains distinct from not
using `-r`. Numeric limits of zero disable the corresponding limit.

The file accepts blank lines and `#` comments. Unknown keys are preserved with
a warning; malformed, unreadable, or unwritable state stops the run. State
is written before factoring using a temporary file and replacement. Existing
state-file comments and formatting are not preserved when it is rewritten.
Integrity and termination tests (`-t` and `-u`) do not access state, and
do not use FactorDB. As with checkpoints, run only one Aliqueit process per
sequence at a time.

## FactorDB integration

The three independent settings `factordb_import`, `factordb_lookup`, and
`factordb_report` in `aliqueit.ini` are disabled by default. Import retrieves
sequence history only if the ELF is missing and no `-i` was given; a failed
import stops the run without replacing an existing file. Lookup checks local
known factors and trial division first. For terms with fewer than
`factordb_sequence_view_digits` digits (default 70), it tries `sequence_view`,
then falls back to `get_factors` when the view is unusable; larger terms use
`get_factors` directly. Set the threshold to 0 to use `get_factors` for all
terms.

Automatic reporting submits known factors after each saved term. It stops at
the first term with no nontrivial factor and resumes in order at a later
opportunity. API failures and rate limits warn and defer further requests
while local factoring continues; the initial import is the exception.

Use `-s 0 <sequence>` to report from the saved submission index, inclusively;
this requires a state file and may repeat the last successful report. Use
`-s N <sequence>` with a positive index to report from N even if state is
missing or its cursor differs. A new state file is created only after a
successful report, with its starting index set to the last ELF index.
Explicit submission works regardless of the INI switches and fails on an
unreportable line or API error without advancing past it.

## External factoring programs

* [Most everything, incl. x64 versions](http://gilchrist.ca/jeff/factoring/)
* [GMP-ECM](https://gitlab.inria.fr/zimmerma/ecm)
* [Msieve](http://sourceforge.net/projects/msieve/)
* [YAFU](http://sourceforge.net/projects/yafu/)
* [CADO-NFS](https://gitlab.com/cado-nfs/cado-nfs)

Set `cadonfs_cmd` to the CADO-NFS command. Each GNFS run uses a
`gnfs_<number>` subdirectory of Aliqueit's startup working directory. It is
removed after factors are found and retained otherwise for resuming. Aliqueit
checks its single `.log` file for factors before resuming with the
`.parameters_snapshot.<number>` file with the highest number. If either
required file is missing, multiple logs exist, or multiple snapshots share the
highest number,
the work directory is retained, an error is reported, and Aliqueit exits.
Directory creation
uses the operating system API; the legacy `makedir_cmd` setting is ignored.

## Tutorials

* [Set up Aliqueit on an Ubuntu computer](http://www.starreloaders.com/edhall/AliWin/AliqueitLinstall.html)
* [Set up Aliqueit and a GUI on a Windows computer](http://www.starreloaders.com/edhall/AliWin/AliWin.html)
