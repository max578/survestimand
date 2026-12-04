# Describe the registry conformance contract

Return the field-level contract that every registered `fit` closure must
honour: the names of the fields a normalised fit result carries, so that
[`survestimand()`](https://max578.github.io/survestimand/reference/survestimand.md)
and every downstream verb can rely on one shape. Use
[`sest_validate_method()`](https://max578.github.io/survestimand/reference/sest_validate_method.md)
to check a specific method against it.

## Usage

``` r
sest_contract()
```

## Value

A character vector of the required field names.

## See also

[`sest_validate_method()`](https://max578.github.io/survestimand/reference/sest_validate_method.md),
[`sest_register()`](https://max578.github.io/survestimand/reference/sest_register.md).

Other method-registry:
[`sest_methods()`](https://max578.github.io/survestimand/reference/sest_methods.md),
[`sest_register()`](https://max578.github.io/survestimand/reference/sest_register.md),
[`sest_validate_method()`](https://max578.github.io/survestimand/reference/sest_validate_method.md)

## Examples

``` r
sest_contract()
#> [1] "raw"      "coef"     "vcov"     "loglik"   "n"        "n_events" "kind"    
#> [8] "backend" 
```
