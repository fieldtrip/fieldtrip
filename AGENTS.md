# AGENTS.md

This file provides guidance to AI coding agents when working with code in this repository.

## What this is

FieldTrip is an open-source MATLAB toolbox for the analysis of MEG, EEG, iEEG and other
neurophysiological data: reading dozens of file formats, preprocessing, spectral and
time-frequency analysis, connectivity, forward and inverse source modeling, statistics,
plotting, and real-time acquisition. Users write analysis scripts that chain high-level
`ft_xxx` functions, passing a `cfg` structure and data structures from one to the next.

The reference walkthrough for how a high-level function should look is `ft_examplefunction.m`
in the repository root. Read it before writing or changing any high-level function, and
read the architecture page: <https://www.fieldtriptoolbox.org/development/architecture/>.

## AI-assistance policy (read first)

The human opening the pull request is the sole author. They must understand and be able to
defend every line. Do not add `Co-Authored-By:` trailers for AI tools, and do not paste
agent-written text into issues, PR descriptions, or mailing-list posts; the human writes
those in their own words. Disclose AI assistance in the PR as the maintainers require.
Optimize for the reviewer and for long-term maintainability, not for output volume. Code in
FieldTrip is kept for decades, and scripts people wrote years ago must keep working.

## Before coding

- State your assumptions. If the request has several plausible readings, list them and ask.
- Look for an existing function first (`utilities/`, `private/` in the relevant module,
  `ft_getopt`, `ft_checkdata`, `ft_channelselection`, `ft_findcfg`, ...). Do not re-implement.
- For anything beyond a local fix, sketch the design in a few sentences for the human and
  agree it is the smallest one that works before writing code.
- Define a verifiable success criterion. For a bug fix: reproduce with a failing test, fix,
  then pass the test.

## When coding

- Don't use object-oriented code, even though MATLAB supports it.
- Code for human-readability, consistency, only then for efficiency.

## Running MATLAB

Run non-interactively with `-batch` (adjust the MATLAB path to the local install):

```
matlab -batch "addpath('/path/to/fieldtrip'); ft_defaults; your_command"
```

Always call `ft_defaults` after adding only the FieldTrip root to the path. It sets up the
rest of the path (modules, `utilities`, `compat`, etc.) and default `ft_default` options. Never
use `addpath(genpath(...))` on the FieldTrip tree, because `private/` directories and `external/`
must not end up on the path that way.

Octave is partially supported for some functionality, but MATLAB is the reference
environment.

## Repository layout

| Directory | Purpose |
| --- | --- |
| `ft_*.m` (root) | High-level user functions, `ft_datatype_*`, `ft_checkconfig`, `ft_checkdata`, `ft_defaults`, ... |
| `fileio/` | Reading/writing EEG/MEG formats (`ft_read_*`, `ft_write_*`); low-level and self-contained |
| `forward/` | Volume conduction and leadfield computation; low-level and self-contained |
| `inverse/` | Source reconstruction algorithms; low-level and self-contained |
| `preproc/` | Filtering, detrending, re-referencing, and other signal-level processing |
| `specest/` | Spectral estimation |
| `connectivity/` | Connectivity measures |
| `plotting/` | Low-level plotting and GUI helpers |
| `utilities/` | Shared helpers (`ft_getopt`, `ft_setopt`, `ft_warning`, ...), callable from every level |
| `trialfun/`, `statfun/` | Trial definition functions and statistics functions used via `cfg` |
| `private/` | Private helper functions of the root, not callable by end users |
| `<module>/private/` | Private helpers of one module |
| `compat/` | Drop-in replacements for newer MATLAB functions on older versions |
| `external/` | Third-party code, kept as upstream as possible |
| `contrib/` | Contributed code that is not part of the core toolbox |
| `realtime/`, `peer/`, `qsub/` | Real-time acquisition and distributed/batch execution |
| `src/` | C/C++ source for MEX files |
| `test/` | Regression and unit tests |

Run `ls` to check the current layout before relying on this table.

## Architecture

### Three levels of functions

1. **High-level functions** (`ft_xxx`, take `cfg` as first argument, live in the root and
   module directories). Signature: `[outputargs] = ft_functionname(cfg, inputargs)`. They do
   bookkeeping (check config, check data, select channels/trials, track provenance) and hand
   the numerical work to low-level code.
2. **Low-level utility and algorithm functions** (no `cfg` but key-value pairs). The algorithms
   inside modules are on the path and can be used by power-users but are not meant for regular
   users. Keep their API consistent.
3. **Private functions** (in `private/` directories). Not callable by the end user by design.
   Put new helper code here unless there is a reason users should see it.

### Modular dependency rules

- A function may call functions in its own directory, in directories at the same level, or in
  directories lower in the hierarchy. **Low-level code must never call high-level functions.**
  The exception is `utilities/`, which can be called from anywhere.
- Low-level modules (`fileio`, `forward`, `inverse`, `preproc`, `specest`, `connectivity`,
  `plotting`, `qsub`) should be **self-contained**: if you copy the directory out of FieldTrip it
  should still work. Some of these directories are shared with other toolboxes (for example
  EEGLAB plugins use `fileio`), so do not introduce a dependency on the FieldTrip root or on `ft_*`
  high-level functions from them. Check for existing usage of `ft_hastoolbox`, `ft_warning`,
  and `ft_error` in the module to follow the established pattern.
- When adding a function, first decide which module it belongs to, and keep the dependency
  direction intact.

### Configuration (`cfg`) handling

- Every high-level function calls `ft_checkconfig` early to validate `cfg`, warn about
  deprecated options, and translate renamed or old-style options (`'renamed'`, `'deprecated'`,
  `'forbidden'`, `'required'`, `'allowed'`, `'deprecatedval'`, ...). When you rename or remove an option, add a rule
  here so analysis scripts from earlier years keep working (with a warning).
- Read options with `ft_getopt` (with a default) rather than `isfield` chains, and set them
  with `ft_setopt`. Document every option in the help text.
- Do not add a new `cfg` option without a demonstrated need. Every option is documented,
  tested, tracked in provenance, and supported for years.
- Use consistend `cfg` options where possible, so that multiple functions with the same 
  desired functionality use the same `cfg` options.
- Do not mutate the `cfg` of the caller in a way that leaks out; the output `cfg` is a
  record of what was done (see provenance below).

### Data structures and `ft_datatype`

- Data structures (`raw`, `timelock`, `freq`, `source`, `volume`, `mesh`, `grid`, `comp`, ...) are plain
  MATLAB structs, specified by the `ft_datatype_xxx` functions, which also document the
  history of changes to each structure.
- High-level functions call `ft_checkdata` on their input to verify consistency, convert
  between data types if needed, and upgrade old structures to the current standard. Users
  reload `.mat` files years later, so this must keep working.
- If you add or change a field in a data structure, update the corresponding
  `ft_datatype_xxx` (including its history/version notes and upgrade path) and `ft_checkdata`.
  Do not change a structure silently in one function.
- Prefer a plain struct. FieldTrip avoids object-oriented MATLAB beyond a few exceptions,
  because typical users cannot easily inspect or modify objects.

### Pre- and postamble

High-level functions bracket their body with `ft_preamble` and `ft_postamble`, which are
**scripts that run in the caller's workspace**. They initialize the path/notification system
and debugging, load input data from disk when `cfg.inputfile` is given, track provenance, and
at the end handle `cfg.outputfile`, history, and provenance.

- Follow the exact preamble/postamble sequence used in `ft_examplefunction.m`.
- Because they share the caller's workspace, do not reuse the variable names these scripts
  create, and do not reorder or omit them in a high-level function.
- Provenance (`cfg.previous`, `cfg.version`, `cfg.callinfo`) is how FieldTrip makes analyses
  reproducible. Do not strip or overwrite it.

### Messages to the user

Use `ft_error`, `ft_warning`, `ft_notice`, `ft_info`, `ft_debug`, and `ft_progress`
(not plain `error`, `warning`, `disp`, or `fprintf`) so that verbosity can be controlled
and messages are consistent. Error messages should say what the user should change.
Time-consuming loops should report progress.

## Regression testing

Run tests (see <https://www.fieldtriptoolbox.org/development/testing/>):

```
% a single test
matlab -batch "addpath('/path/to/fieldtrip'); ft_defaults; cd('/path/to/fieldtrip/test'); test_ft_preprocessing"
```

Tests live in `test/` as `test_*.m` scripts or functions, often named after the function or
bug they cover (`test_ft_xxx`, `test_bug1234`). Many existing tests depend on data from the
FieldTrip test/tutorial data repository that may not be available locally: say so instead of
skipping them silently. Prefer small synthetic data (`ft_freqsimulation`, `ft_connectivitysimulation`,
or data you build inline) for new tests. 

Tests that were written in response to a reported issue on the old Bugzilla server have the
name `test_bug*.m` and have corresponding documentation and communication on <https://bugzilla.fieldtriptoolbox.org/bug/>.
Tests that were written in response to a reported issue on GitHub have the name `test_issue*.m`
and tests related to pull requests on GitHub have the name `test_pull*.m`. These have corresponding
documentation and communication on <https://github.com/fieldtrip/fieldtrip/issues/>.

MEX files are built from `src/` (see `ft_compile_mex`); do not commit binaries, these are
managed by the maintainers.

Before handing work back, at minimum run the tests relevant to the changed code, open
`ft_defaults` and the changed function in a clean MATLAB session to verify nothing errors, and
check that `help ft_yourfunction` renders correctly. Report failures rather than working around them.

## Boundaries

Ask the human first before:

- adding, renaming, removing, or deprecating a public function or `cfg` option;
- changing a data structure specification (`ft_datatype_*`);
- adding a new dependency or third-party code under `external/`;
- changing a function signature or default behavior (numerical results should not change
  silently between versions);
- touching `.github/` workflows or release/build configuration;
- raising the minimum supported MATLAB version.

Never:

- add AI co-authorship trailers or agent-written text to commits, issues, or PRs;
- skip, loosen, or delete an existing test to make a change pass;
- make low-level code call high-level functions, or make a self-contained module depend on
  the FieldTrip root;
- edit code in `external/` to fix a FieldTrip problem, if the problem can be worked around in FieldTrip;
- commit data files or large binaries;
- adapt code whose license is incompatible with FieldTrip's license (GPL-3.0-or-later,
  see `LICENSE` and the file headers) or whose license cannot be determined. Attribute adapted code in a comment.

## Keep changes small

A big diff is a cost, not an accomplishment.

- Make the smallest change that delivers the behavior asked for; every changed line should
  trace to the task.
- Do not refactor, reformat, or "clean up" adjacent code, and do not remove pre-existing dead code
  unless asked. Style-only changes make blame and review harder.
- Remove variables and functions that your change made unused.
- YAGNI: no speculative options, compatibility shims, or defensive code for impossible states.
- Stop and re-plan if a change grows past roughly 150 new lines, or needs a new module, new
  dependency, or new test file.
- Add to an existing test before writing a new one.

## Code conventions

- Function and file names: lowercase, `ft_` prefix for high-level functions, underscores
  only where the existing naming scheme does (`ft_read_header`, `ft_freqanalysis`). Match
  neighbors in the same directory.
- Indentation: 2 spaces, no tabs. The codebase is not perfectly consistent; match the
  surrounding file instead of reformatting it.
- Every public function starts with a help block: one-line summary, `Use as` section with
  call signatures, description of input data and output data, the list of configurable
  options (`cfg.xxx = ...`), and a `See also` line at the end for cross-linking. The website's
  reference documentation is generated from this help text, so keep it accurate.
- Keep the copyright and license header of the file.
- Backward compatibility: FieldTrip supports MATLAB versions up to roughly five years old.
  Do not use newer language features without checking. If a useful newer function is missing in
  older releases, a drop-in replacement can go into the appropriate `compat/` directory, rather than
  rewriting calls.
- Optional external toolboxes are checked with `ft_hastoolbox` before use, and it fails with a helpful message
  if the toolbox is missing.
- Do not use `eval`, `evalin`, or `assignin` in new code, except in the pre/postamble pattern that already exists.
- Do not change the output of existing functions for the same input without a deprecation path.

## Documentation

- The website (<https://www.fieldtriptoolbox.org>) is built from a separate repository; function
  help text in this repo is the source of the reference documentation.
- When writing documentation text, write FieldTrip with capital F and T. Put function names in
  bold without `.m`.
- New functionality should come with a tutorial, example, or FAQ entry in the website
  repository; mention this to the human.

## Git workflow

- The default branch is `master`. Open PRs against it from a feature branch in a fork.
- Keep commits focused, with a short imperative summary. Do not bypass hooks.
- Reference the issue number (`Fixes #NNNN`) when one exists.
