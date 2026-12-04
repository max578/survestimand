# Validate a registered method against the contract

Fit a registered method on the supplied data and check that its
normalised result honours the registry contract
([`sest_contract()`](https://max578.github.io/survestimand/reference/sest_contract.md)):
every required field is present and of the right type. When the method's
backend is not installed the check is skipped rather than failed.

## Usage

``` r
sest_validate_method(name, formula, data, ...)
```

## Arguments

- name:

  Character registry key to validate.

- formula:

  A model formula appropriate for the method (competing-risks and
  recurrent methods need the matching multi-state or counting-process
  response).

- data:

  A data frame to fit on.

- ...:

  Passed to the method's `fit` closure.

## Value

A list with `method`, `ok` (`TRUE` / `FALSE`, or `NA` when skipped),
`missing` (any absent fields), `failed` (fields failing their type
check) and `reason` (why it was skipped, if it was).

## See also

[`sest_contract()`](https://max578.github.io/survestimand/reference/sest_contract.md)
for the contract,
[`sest_register()`](https://max578.github.io/survestimand/reference/sest_register.md)
to add a method.

Other method-registry:
[`sest_contract()`](https://max578.github.io/survestimand/reference/sest_contract.md),
[`sest_methods()`](https://max578.github.io/survestimand/reference/sest_methods.md),
[`sest_register()`](https://max578.github.io/survestimand/reference/sest_register.md)

## Examples

``` r
sest_validate_method("cox", survival::Surv(time, status) ~ age,
                        survival::lung)
#> $method
#> [1] "cox"
#> 
#> $ok
#> [1] TRUE
#> 
#> $missing
#> character(0)
#> 
#> $failed
#> character(0)
#> 
#> $reason
#> [1] NA
#> 
```
