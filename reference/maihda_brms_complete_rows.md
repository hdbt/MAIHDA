# The rows brms keeps of the data it is given

brms drops a row where a column that a term of the formula names has a
missing value, even if the term itself has one, as `is.na(x)` does, or
where one of the expressions it evaluates is missing: the outcome (`y`
of `y | trials(n)`), each ordinary term of the fixed part and of the
random slopes, and the arguments of a term of its own (`log(x)` of
`s(log(x))`). A term taken out with `-` drops no row.

## Usage

``` r
maihda_brms_complete_rows(formula, data)
```

## Arguments

- formula:

  The (pre-weights-injection) model formula.

- data:

  The data brms is given.

## Value

A logical vector over the rows of `data`.
