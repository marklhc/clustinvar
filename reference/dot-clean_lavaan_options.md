# Clean lavaan options for cluster-level fitting

Extracts the option list from a fitted model and removes internal
dot-prefixed options that should not be passed to subsequent
[`lavaan()`](https://rdrr.io/pkg/lavaan/man/lavaan.html) calls, along
with `"cmd"`, `"model.type"`, and `"optim.bounds"`.

## Usage

``` r
.clean_lavaan_options(fit)
```

## Arguments

- fit:

  A fitted lavaan object.

## Value

List of cleaned options (without dot-prefixed keys, `"cmd"`,
`"model.type"`, `"optim.bounds"`, and `"rotation.args"`).

## Details

- `"cmd"`/`"model.type"` record how the reference model was originally
  fit (e.g., `cmd = "cfa"`, `model.type = "efa"`); wrapper functions
  like
  [`lavaan::cfa()`](https://rdrr.io/pkg/lavaan/man/cfa.html)/[`lavaan::sem()`](https://rdrr.io/pkg/lavaan/man/sem.html)
  overwrite these by name when re-fitting, but
  [`lavaan::efa()`](https://rdrr.io/pkg/lavaan/man/efa.html) does not,
  so passing them through causes a "duplicated snake_cased name" error
  for per-cluster EFA fits.

- `"optim.bounds"` is the internal, expanded form of the user-facing
  `"bounds"` option (populated automatically e.g. by
  `bounds = "pos.var"`, the default for
  [`lavaan::efa()`](https://rdrr.io/pkg/lavaan/man/efa.html)). Supplying
  both simultaneously to a new fit call raises a "bounds and
  optim.bounds arguments can not be used together" error; `"bounds"`
  alone is sufficient to re-derive it.

- `"rotation.args"` (from EFA reference fits) holds the reference fit's
  rotation arguments. Per-cluster fits always rotate with
  `rotation = "none"` (see
  [`.fast_lavaan_options()`](https://marklhc.github.io/clustinvar/reference/dot-fast_lavaan_options.md)),
  so these arguments are irrelevant for re-fits, and passing them
  through makes
  [`lavaan::efa()`](https://rdrr.io/pkg/lavaan/man/efa.html) warn that
  `rotation_args` is deprecated (lavaan \>= 0.7-2).
