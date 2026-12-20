# aliqueit
[![Build status](https://ci.appveyor.com/api/projects/status/blfr3d71p8br2njo/branch/master?svg=true)](https://ci.appveyor.com/project/ChristianBeer/aliqueit/branch/master)

A C++ program for computing and verifying aliquot sequences. Designed to be run autonomously.

The actual factoring is mostly done with external programs. Trial division and Pollard rho are done internally, P-1/P+1/ECM are done with GMP-ECM, QS is done with Msieve or YAFU, and GNFS is done with CADO-NFS. Aliqueit tries to minimise the time spent factoring by running different methods to different depths depending on the composite size, though you're better off just using the "-y" argument and letting YAFU handle all that nowadays.

The code can be compiled on Linux using gcc and Windows using Visual Studio. You'll need a GMP lib for your platform.

Author: Mikael Klasson
Orignal site: http://mklasson.com/aliquot.php

Currently maintained by: Christian Beer

## Building on Linux
* Install [GMPlib](https://gmplib.org/) either using your package manager or compile from source on your own. Best place symlinks to header and library files in `3rdParty/` to your preferred version of GMP.
* If you have cmake installed you can change into `build/` and run `cmake .. && make` and get the executable. If you don't have cmake you can also use `make` in `src/` directly (after modifying paths in `src/Makefile`).

## Building on Windows
This is the way automated builds are working right now but if you install [cmake](https://cmake.org/) this also works locally.
* Get a precompiled GMP library from https://github.com/ShiftMediaProject/gmp/releases and unpack into `3rdParty/`. Or build your own GMP/MPIR library and copy the artifacts to `3rdParty/`.
* Generate the solution and project files using cmake like this: `cd build; cmake .. -G "Visual Studio 14 2015 Win64"`. Other versions should work too.
* Open the `build/aliqueit.sln` solution file and build the main project.

## Running tests
CTest is enabled by default when configuring with CMake. From the repository root, configure the build, build the targets, and run the tests with:

```sh
cmake -S . -B testbuild
cmake --build testbuild
ctest --test-dir testbuild --output-on-failure
```

The current unit tests cover utility functions and configuration defaults. They do not require external factoring programs.

The optional POSIX interruption test uses Python 3.6 or newer and a mock
factoring program; it does not require the real factoring tools:

```sh
cmake -S . -B testbuild -DALIQUEIT_INTERRUPT_TESTS=ON
cmake --build testbuild --target aliqueit
ctest --test-dir testbuild -L interrupt --output-on-failure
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
be recovered. Neither index changes on later runs, including runs with `-i`.
Submission does not yet use or update the submission index.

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
submission (`-s`) is unchanged. As with checkpoints, run only one Aliqueit
process per sequence at a time.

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
