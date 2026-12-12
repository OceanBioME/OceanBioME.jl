---
paths:
  - src/**/*.jl
---

# Kernel and Tendency Function Rules

OceanBioME code runs on CPU and CUDA GPUs. Two kinds of code execute on the device:

1. **Biogeochemical tendency functions**, called per grid point from Oceananigans' tracer tendency
   kernels, e.g. `(bgc::NPD)(i, j, k, grid, val_name::Val, clock, fields, auxiliary_fields)`,
   `component_tendency(i, j, k, grid, component, val_name, bgc, clock, fields, auxiliary_fields)`,
   NPD component functions (`nutrient_uptake`, `dissolved_waste`, ...), and continuous-form
   `(bgc)(::Val{:P}, x, y, z, t, tracers...)`
2. **OceanBioME's own kernels** in `Sediments/`, `Particles/`, `Utils/negative_tracers.jl`, etc.

Both must follow the rules below.

## Requirements

- Mark every function called from a tendency or kernel `@inline`
- Keep them **type-stable** and **allocation-free**
- Use `ifelse` — never short-circuiting `if`/`else` or ternary `?`/`:` in kernels
- No error messages, `@warn`, or `println` inside kernels/tendencies
- Models **never** go inside kernels
- Dispatch on `Val{:tracer_name}` to select per-tracer behaviour; never compare symbols at runtime
- Own kernels use KernelAbstractions.jl (`@kernel`, `@index`) launched with
  `launch!(arch, grid, :xyz | :xy, kernel!, args...)` from `Oceananigans.Utils`
- **Never loop over grid points outside kernels**
- **Use literal zeros**: `max(0, a)` not `max(zero(FT), a)`. Julia handles type promotion

## GPU adaptation

- Any struct passed into a kernel that holds fields, arrays, or other adaptable members needs an
  `Adapt.adapt_structure` method (see existing `adapts.jl` / `adapt_show_methods.jl` files)
- Structs that hold only `FT` parameters and singletons adapt automatically

## Type Stability

- All structs must be concretely typed (parametric in `FT` for parameters)
- Julia can infer types; use annotations primarily for **multiple dispatch**
- Tracer names used as type parameters should be wrapped in `Val` (e.g. `edible_detritus_name :: Val{EN}`)

## Numeric Types

- **Never hardcode Float64** in kernels/tendencies: no literal `0.0` or `1.0`
- Use `zero(grid)`, `one(grid)`, `convert(FT, 1//2)`, or rational literals
- Use `on_architecture` for data transfers — never manual `Array()` / `CuArray()` calls

## Memory Efficiency

- Favor inline computations over allocating temporary memory
- Design solutions that work within the existing framework (auxiliary fields, `update_biogeochemical_state!`)

## Staggered Grid & Indexing

- Velocities (including sinking velocities) live at cell faces, tracers at cell centres
- Take care of location when computing fluxes (e.g. sinking into sediments at the bottom face)
- **Always use 3D indexing** for fields (`field[i, j, k]`), including box models and columns

## Closure Captures

- **Never reassign a variable captured by a closure that reaches a GPU kernel** (masks,
  forcings, boundary conditions). Reassignment turns the capture into a `Core.Box`, the
  closure stops being `isbits`, and the kernel launch fails — often only at run time on GPU.
- Compute with single-assignment names instead: `λ₁ˡ, λ₂ˡ = x_domain(grid)` then
  `λ₁ = all_reduce(min, λ₁ˡ, arch)` — never `λ₁ = ...` followed by `λ₁ = f(λ₁)`.
- When in doubt, check `isbits(closure)` before launching.

## Dispatch Over Branching

- No value-level guards (`haskey`, `isnothing` chains) inside small GPU helper functions;
  make the decision once outside the kernel — fetch with `get(container, key, nothing)` —
  and provide a `::Nothing` method for the missing case.
- A `MethodError` on an unhandled combination is the intended "not implemented" signal;
  don't paper over it with runtime branches.
