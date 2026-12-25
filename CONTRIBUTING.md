# Contributing to Graph Research Engine

Start with the [project overview](https://github.com/Nikolay-Gorshkov/graph-research-engine#readme).
The Python application calls a C++23 extension through pybind11. The standalone
programs under `research/` check published results independently. Keep their
compiler settings and inputs separate from the extension build.

## Build and test

Run these commands from the repository root with Python 3.12, uv or pip,
CMake 3.20 or newer, and a C++23 compiler available.

```sh
./setup.sh
.venv/bin/python -m pytest -q
```

The browser test uses Playwright from `scratch/ui-venv` and the Chromium
executable specified by `GRE_TEST_BROWSER`. Treat a skipped test as a gap in
coverage and record it in the change description.

For the archived results, use Python 3.11 or newer with assertions enabled.
The full suite also needs a C++20 compiler available as `c++`.

```sh
python3 -B research/run_all.py --full
python3 -B research/triangles9.py
```

The checks read `research/SHA256SUMS`. Review each intentional input change
before updating the corresponding digest. The standalone copy of
`src/antipode_rows.cpp` also has a digest in `research/origin.json`.
Keep the original archive and the published numerical tables intact.
Do not define `NDEBUG` for standalone checkers. Some assertions perform input
operations and insertions into sets.

## C++ style

Use the LLVM-based settings in `.clang-format`. Indent by four spaces, attach
opening braces, and keep pointers and references next to the type, as in
`Graph* graph` and `const Graph& graph`. Aim for 100 columns. Save source files as
UTF-8 with LF line endings. Preserve include order, macros, literals and the
existing sequence of C++ tokens in formatting changes.

Follow the conventions of the surrounding module. Types typically use
`PascalCase`, functions and local variables use lowercase names with underscores
where needed, and compile-time switches include names such as `GRE_exact`.
Short names such as `n`, `k` and `w` correspond to mathematical parameters.
Keep public names and serialized fields stable.

Check the tracked sources with clang-format 21. Run the second command only on a
file you intend to edit. Review its diff before staging it.

```sh
git ls-files -z -- '*.cpp' '*.hpp' | xargs -0 clang-format --dry-run --Werror
clang-format -i cpp/search_graph.hpp
git diff --check
```

Four standalone programs retain the line layout of their assertions. A failed
assertion reports its source line and the text of its condition. Keep the marked
regions in those files stable. Detailed documentation for these regions follows
the executable code in the same file.

## Comments and API documentation

Write **all Doxygen descriptions in Russian**, including file summaries,
parameters, return values, fields, notes, and exceptions. Preserve the spelling
of C++ names, commands, units and Doxygen tags. Keep existing meaningful
comments. Use English for new ordinary implementation comments that explain
invariants or a non-obvious choice.

Describe a public interface once, next to its declaration. Use `@file` and
`@brief` for files. Match each `@param` to a parameter name and indicate the
direction. Use `@tparam` for template parameters and `@return` for a returned
value. Document exceptions, ownership and limits only when the implementation
supports the statement.

```cpp
/**
 * @brief Выделяет один бит маски вершин.
 * @param[in] i Позиция бита.
 * @return Маска с единственным установленным битом i.
 */
Mask at(int i);
```

Generate the local HTML reference using Doxygen. The optional second command
enables dependency diagrams when Graphviz provides `dot`.

```sh
doxygen Doxyfile
GRE_HAVE_DOT=YES doxygen Doxyfile
```

Open `build-doxygen/html/index.html` and review any diagnostics. Keep generated
files under the ignored build-doxygen directory.

## Static analysis

Generate a compilation database for the existing Release build. Use clang-tidy
in diagnostic mode and inspect its findings before considering a separate code
change. The configured checks cover the Clang analyzer, common bugs, language
updates, performance, readability and the C++ Core Guidelines.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
clang-tidy -p build cpp/exact.cpp cpp/module.cpp cpp/search.cpp
for file in research/src/algorithms.cpp research/src/catalog.cpp; do
    clang-tidy "$file" -- -std=c++17
done
for file in research/independent7.cpp research/src/antipode_rows.cpp research/src/seven.cpp; do
    clang-tidy "$file" -- -std=c++20
done
```

## Submitting a change

Use a short Conventional Commits subject such as
`docs(search): explain the checkpoint format` or
`style(exact): align declarations`. Keep formatting, numerical changes and data
updates in separate commits. Include the commands you ran, the observed results,
and any platform or data limitations in your review notes.
