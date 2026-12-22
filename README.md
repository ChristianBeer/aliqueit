# aliqueit
[![Build status](https://ci.appveyor.com/api/projects/status/blfr3d71p8br2njo/branch/master?svg=true)](https://ci.appveyor.com/project/ChristianBeer/aliqueit/branch/master)

A C++ program for computing and verifying aliquot sequences. Aliqueit runs autonomously and uses external specialized factoring programs to efficiently decompose numbers into their prime factors.

An aliquot sequence starts with a number and repeatedly computes the sum of proper divisors. For example, starting with 12 (divisors: 1,2,3,4,6): the next value is 1+2+3+4+6 = 16, then 16→15, 15→24, etc. Some sequences terminate at 1, some cycle, and some continue indefinitely.

**Author**: Original by Mikael Klasson (http://mklasson.com/aliquot.php)  
**Current Maintainer**: Christian Beer

## System Requirements

**Build Requirements**:
- C++11 compiler (GCC on Linux, Visual Studio 2019+ on Windows)
- CMake 3.13 or newer
- GMP development library
- libcurl development library with HTTPS support

**Runtime Requirements**:
- GMP runtime library
- libcurl runtime library with certificate verification support
- (Optional) Factoring programs: GMP-ECM, YAFU, Msieve, CADO-NFS

**Supported Platforms**: Linux, Windows, and other Unix-like systems

## Quick Start

To start computing a sequence:

```bash
aliqueit 162126
```

This will:
1. Verify any existing results file (`alq_162126.elf`)
2. Resume from where it left off, or start from the beginning
3. Compute successive terms indefinitely (or until a termination condition)

Interrupt with Ctrl+C for graceful shutdown.

## Building on Linux

For Debian or Ubuntu, install the compiler and development packages:

```bash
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

## Command-Line Options

### Basic Usage

```bash
aliqueit [options] <sequence>
```

### Options

**Factorization Control**:
- `-f <factor>`: Add a known factor (can be used multiple times)
- `-e`: Skip ECM on current iteration; go straight to QS/GNFS
- `-y`: Use YAFU instead of Msieve (overrides config)

**Stopping Conditions** (can be combined):
- `-d <max_digits>`: Stop when sequence reaches this many digits
- `-c <max_cofactor>`: Stop after ECM leaves a cofactor with this many digits behind
- `-b`: With `-c` and `-d`, only stop when BOTH limits are met
- `-q`: Stop after factoring the first number

**Advanced Options**:
- `-m <max_ecm_level>`: Limit ECM to this level (1=20-digit, 2=25-digit, etc.)
- `-p`: Run at idle priority
- `-i <index> <value>`: Resume from arbitrary index with given value
- `--reset-state-options`: Clear all saved options from state file

**Testing/Verification**:
- `-t`: Verify an existing ELF file for correctness
- `-u`: Same as `-t` but exit with status 0 only if sequence terminates correctly

**FactorDB**:
- `-s 0 <sequence>`: Report all factors to FactorDB from saved submission point
- `-s N <sequence>`: Report all factors to FactorDB starting from index N

### Examples

Start sequence 162126 and stop after a term reaches 100 digits:
```bash
aliqueit -d 100 162126
```

Work on a sequence with known factors:
```bash
aliqueit -f 123456789 -f 987654321 162126
```

Verify an existing result file:
```bash
aliqueit -t 162126
```

Skip ECM and proceed to quadratic sieve:
```bash
aliqueit -e 162126
```

Resume from a specific point in the sequence:
```bash
aliqueit -i 50 123456789 162126
```

Work on a sequence but stop if the cofactor gets larger than 30 digits:
```bash
aliqueit -c 30 162126
```

## Testing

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

## Program Behavior

### Checkpoint and State Files

Aliqueit automatically saves progress between runs:

- **Result File** (`alq_<sequence>.elf`): Complete sequence results, one line per term
- **State File** (`alq_<sequence>.state`): Sequence configuration and progress
- **Checkpoint File** (`alq_<sequence>.ckp`): Known factors for the current term

On next run, Aliqueit automatically resumes from the last saved state.

**Important**: Run only one Aliqueit process per sequence at a time. Concurrent access can corrupt checkpoint files.

### Interrupting a Run

**On POSIX systems (Linux, macOS)**:
- Press Ctrl+C to interrupt
- Aliqueit allows 2 seconds for the active factoring program to exit gracefully
- If not, sends SIGTERM and waits 1 second
- If still not exited, sends SIGKILL before exiting with status 130
- Checkpoint files are saved before final termination

**On Windows**:
- Press Ctrl+C to interrupt
- Aliqueit performs graceful shutdown

**Note**: Forced termination of an external factoring program may prevent it from saving checkpoints. If you interrupt frequently, some factoring progress may be lost.

### Options Persistence

The options `-y`, `-m`, `-c`, `-d`, `-b`, and `-r` are saved to the state file and reused on future runs with the same sequence. Options provided on the command line override saved values.

Use `--reset-state-options` to clear all saved options before a new run.

### Verifying Results

To verify that an existing result file is correct:

```bash
aliqueit -t <sequence>
```

This checks:
- Each sequence value is computed correctly from the previous value
- All factorizations are valid
- Indices increment properly
- If the last line is incomplete, it is truncated and resumed

The program exits quietly on success. Add `-u` to exit with status 0 only if the sequence terminates correctly.

## Configuration

Aliqueit is configured via `aliqueit.ini`. Key settings:

- **Factoring Programs**: Specify paths to `ecm_cmd`, `yafu_cmd`, `msieve_cmd`, `cadonfs_cmd`
- **FactorDB**: Enable `factordb_import`, `factordb_lookup`, `factordb_report` to interact with FactorDB
- **Thresholds**: Configure ECM depth, QS/GNFS digit thresholds, output suppression
- **Performance**: Tune B1/B2 scales for ECM, P-1, and P+1

For detailed configuration documentation, see [TECHNICAL.md](TECHNICAL.md).

## Troubleshooting

**Program crashes immediately**:
- Check that GMP and libcurl libraries are available
- On Windows, ensure DLLs are in PATH or alongside the executable

**"Can't find ecm" or other program errors**:
- Edit `aliqueit.ini` and specify full paths to `ecm_cmd`, `yafu_cmd`, etc.
- Verify the programs are installed and executable
- On Windows, check that program paths don't contain spaces or use quoted paths

**Checkpoint file corruption**:
- Ensure only one Aliqueit process works on each sequence
- Delete `.ckp` file and re-run to start fresh

**State file conflicts**:
- If the `.state` file is corrupted or malformed, delete it
- Aliqueit will create a new one on next run
- Resume points will be lost but the ELF results are preserved

**FactorDB connection failures**:
- Verify Internet connectivity
- Check firewall/proxy settings
- FactorDB may have rate limits; Aliqueit will retry

**Slow factorization**:
- Review ECM depth settings in `aliqueit.ini`
- Consider using YAFU with the `-y` flag
- Ensure external programs (Msieve, YAFU, etc.) are optimized for your CPU

For more details on configuration and program internals, see [TECHNICAL.md](TECHNICAL.md).

## External Factoring Programs

Aliqueit uses external specialized factoring programs. Precompiled binaries and documentation:

* [Precompiled x86/x64 factoring programs](http://gilchrist.ca/jeff/factoring/)
* [GMP-ECM](https://gitlab.inria.fr/zimmerma/ecm)
* [Msieve](http://sourceforge.net/projects/msieve/)
* [YAFU](http://sourceforge.net/projects/yafu/)
* [CADO-NFS](https://gitlab.com/cado-nfs/cado-nfs)

## Tutorials

* [Set up Aliqueit on an Ubuntu computer](http://www.starreloaders.com/edhall/AliWin/AliqueitLinstall.html)
* [Set up Aliqueit and a GUI on a Windows computer](http://www.starreloaders.com/edhall/AliWin/AliWin.html)
