---
paths:
  - examples/**/*.jl
---

# Examples Rules

## Writing Examples

- Start with a `# # [Title](@id anchor)` header and explain what the simulation does and which
  OceanBioME features it demonstrates
- Include the "Install dependencies" block (commented `pkg"add ..."`) like the existing examples
- Let code "speak for itself" — keep explanations concise (Literate style)
- New examples should add value while remaining simple, and should run in reasonable time on CI
- Load with `using OceanBioME, Oceananigans` (plus `Oceananigans.Units`); only import
  unexported names explicitly (`using Oceananigans.Fields: FunctionField`)
- State units of forcing functions and parameters in comments
- End setup-only lines with `nothing #hide` where output would clutter the page
- Only packages in the docs environment (`docs/Project.toml`) are available on CI

## Adding an example to the docs

An example is only built if it is listed in **all** of:
- the `matrix.setup.example_path` list in `.buildkite/pipeline.yml`
- `examples` in `docs/make.jl`
- `EXAMPLES` in `docs/prepare_examples.jl`

(`data_forced.jl` is currently not in these lists.)

## Literate.jl Comment Conventions

- Single `#` comments become markdown blocks in generated documentation
- Double `##` comments remain as code comments within code blocks
- Use single `#` only for narrative text that should render as markdown

## Simulation Idioms

Examples are scripts built on Oceananigans machinery — use that machinery, never hand-rolled
substitutes:

- **Output goes through output writers.** Attach a `JLD2Writer` (or `NetCDFWriter`) with a
  `schedule` to `simulation.output_writers`, and read results back with `FieldTimeSeries` for
  post-processing and animation. Never accumulate arrays, slices, or frames in memory from a
  callback.
- **Save 2-D slices, not 3-D fields.** Full 3-D output overflows the disk. Pass `indices = (:, :, k)`
  (or `(:, j, :)`, `(i, :, :)`) to the writer: it computes and slices each output — plain field,
  `Reduction`, or `AbstractOperation` — at save time. Pick a level with
  `k = searchsortedfirst(znodes(grid, Center()), height)`.
- **Diagnostics are AbstractOperations, saved directly.** Hand operations straight to the writer —
  the operation is recomputed each save, no manual `compute!`. Prefer the model's exported
  diagnostic accessors over hand-rolled arithmetic.
- **Operations auto-interpolate** operands at differing staggered locations; `@at (LX, LY, LZ) op`
  is needed only to *force* a location. Reductions (`maximum`, `minimum`) act directly on `Field`s
  and operations.
- **Never `Array(interior(...))` for plotting, never broadcast fields.** Pass a 2-D `Field`,
  `view(field, …)`, indexed `FieldTimeSeries`, or operation straight to `heatmap!`/`surface!`/
  `lines!` — the Oceananigans Makie extension computes it, NaN-masks immersed cells, drops singleton
  dimensions, reads the field's own coordinates, and moves GPU→CPU. A pointwise anomaly is a lazy
  field op (`fts[n] - fts[1]`), not broadcast arrays.
- **Callbacks are for lightweight actions only**: progress logging, updating forcing fields.
- **Let objects display themselves.** Literate/Documenter renders each block's final value, so
  end blocks with `grid`, `model`, or `fig` instead of `@info`-printing the same information.
  No "wrote a file" notices. Suppress noisy outputs (arrays, frame vectors) with `nothing #hide`;
  embed movies with `# ![](movie.mp4)` markdown.
- **No `const` in example scripts** — it buys nothing at script scope and prevents re-running
  blocks interactively.
