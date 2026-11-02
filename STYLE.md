# Code style

One namespace, `actoralign`. File-local functions are `static`. The only nested namespace is
Highway's per-target namespace inside `simd.cpp`; nothing outside that file names it.

## Layers

| file | owns |
| --- | --- |
| `base.h/.cpp` | integer typedefs, `fatal`, `Arena`, CPU topology |
| `seq.h/.cpp` | bases, `SeqStore`, FASTA parsing, `Scoring` validation |
| `align.h/.cpp` | alignment types, batch planning, kernel selection |
| `simd.cpp` | every kernel, the trace-table fill, `score_batch`, `traceback` |
| `out.h/.cpp` | output formats as string encoders, the `Out` sink |
| `run.h/.cpp` | CAF workers and coordinator |
| `main.cpp` | command line |

A layer includes only layers above it in this table. Tests include `align.h`.

## Names

- Types `PascalCase`: `SeqStore`, `AlignScore`, `OutContext`.
- Functions `layer_verb_noun` in `snake_case`: `arena_push`, `seq_get`, `fasta_load`,
  `batch_plan_make`, `kernel_select`, `out_encode`, `run_align`. Static helpers may drop the
  layer prefix when the file makes it obvious.
- Constants `SCREAMING_SNAKE`: `MAX_SEQ_LEN`, `BEST_BLOCK`, `STRIP_BYTES`.
- Enums are `enum class` with `PascalCase` members: `Mode::Local`, `Kernel::Striped`.

## Shape

- Structs are data: public fields, designated initializers, no methods, no inheritance. The
  exceptions are `Arena` and `ArenaTemp`, which own a resource, and the CAF actor state types.
- Behaviour is free functions taking the struct first: `seq_get(store, id)`, `out_write(out, text)`.
- Mutable arguments are pointers, read-only arguments are values or `const &`. The exception
  is a kernel's state struct in `simd.cpp` (`Striped &s`): every body of the kernel mutates it
  and reads as a shader over `s`. The trace path's `Cigar &` and `TraceTable &` are the same
  exception.
- Templates only where the hardware needs them: `Score` width and the `Local`/`Linear` kernel
  flags. Dispatch through one `switch`, not through lambdas or macros.
- Kernel and traceback scratch comes from the worker's `Arena`. Cold paths (parsing, planning,
  output text) use `std::string` and `std::vector`.
- Flat control flow: early `continue`/`return`, single-statement bodies without braces, no
  nesting deeper than the loop structure of the algorithm requires.

## Errors

- Every input is validated once at the boundary: command-line ranges, `scoring_validate`,
  `fasta_parse`, `out_open`. Boundary failures call `fatal`, which prints `error: ...` and exits 1.
- Nothing inside the boundary checks invariants. There are no assertions. Allocation failure is a
  crash.

## Qualifiers and comments

- No `[[nodiscard]]`, `noexcept` or `constexpr` as decoration. `const` on locals is fine.
- Comments explain a constraint or a non-obvious representation, never what the next line does.
  Names carry the meaning.

## Formatting

`clang-format` with the repository `.clang-format`: 100 columns, K&R braces, four-space
continuation. Run it before committing.
