# The nearest inputs at which the constraint holds

The inputs closest to the entered ones, each measured in SDs of its own
uncertainty, at which every constrained adjusted impact is on its side
of no effect (see
[`dc_constraint()`](https://rasmussenphilip.github.io/deconflate/reference/dc_constraint.md)).
It tells whether the evidence is consistent with the constraint: if
every input moves by less than about 1 SD, adjusted impacts on the wrong
side are within the uncertainty of the inputs; if some input must move
by 2 SD or more, the inputs conflict with the constraint, and the inputs
that move most are where to look (study population, definition,
adjustment).

## Usage

``` r
dc_nearest_inputs(x, all = FALSE)
```

## Arguments

- x:

  A
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  result computed with `constraint`.

- all:

  Show every input (default: those that move by at least 0.01 SD).

## Value

A `dc_nearest` object: `inputs` (key, label, entered and nearest value,
`shift_sd`), `impacts` (each constrained adjusted impact at the entered
and at the nearest inputs, and whether it is held at no effect),
`distance` (square root of the sum of squared shifts), `largest` (the
largest absolute shift), `converged`, `iterations`, `runs` and
`message`. When no inputs within reach satisfy the constraint (typically
because an input that must move has no distribution), also `single`: for
each impact on the wrong side of no effect, the inputs that would, each
on its own with the other inputs as entered, bring it to no effect (up
to five per condition, the smallest relative change first; inputs with
and without a distribution): `input`, `key`, `entered`, `needed`,
`shift_sd` (inputs with a distribution) and `distribution`.

## Details

Each uncertain input `x` (an input with a distribution, a between-study
deviate of pooled rows, the overall risk) is represented by its normal
score `z = qnorm(F(x))`, `F` its distribution function, as in the draws.
The nearest inputs minimise the sum of squared changes of the scores
from those of the entered values, subject to the constraint; the result
is the most likely set of inputs, under their distributions, at which
the constraint holds. Inputs without a distribution stay fixed. The
problem is solved by sequential quadratic programming (the constraint
linearised by central differences at each iteration), with every outcome
together when there are several (they share the prevalences and
associations).

## See also

[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md),
[`dc_constraint()`](https://rasmussenphilip.github.io/deconflate/reference/dc_constraint.md)
