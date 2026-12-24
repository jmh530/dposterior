# Binding arguments

[Back to DPosterior](../README.md) · [Binding example](../examples/binding/app.d) · [Lifetime and evaluation](#lifetime-and-evaluation)

Use [`bindArgs`](../functional/source/posterior/functional.d) when several calls share an argument. For example, bind a probability once to turn `posteriorQuantile` into a lower-quartile estimator.

The `dposterior:functional` package works on its own. The example also uses the core estimators, so add both dependencies to `dub.sdl`.

```sdl
dependency "dposterior" version="~>0.1.1"
dependency "dposterior:functional" version="~>0.1.1"
```

```d run=functional
import posterior : essQuantile, posteriorQuantile;
import posterior.functional : bindArgs, Unbound;

void main() @safe
{
    auto x = [[1., 2, 3, 4, 5, 6]];
    alias lower = bindArgs!(posteriorQuantile, .25);
    assert(lower(x) == 2.25);

    double p = .5;
    alias ess = bindArgs!(essQuantile, p);
    assert(ess(x) == essQuantile(x, .5));
    p = .25;
    assert(ess(x) == essQuantile(x, .25));

    alias at = bindArgs!(posteriorQuantile, x, Unbound);
    assert(at(.75) == 4.75);
}
```

By default, the adapter appends bound arguments after the call arguments. Use `Unbound` to mark explicit positions, filled from left to right.

## Lifetime and evaluation

Binding a variable reads its current value on each call. Give a runtime expression such as `1 - p` a local name before binding it. Keep the variable and its backing storage alive while using the adapter.

If the target returns a borrowed view or saves a reference, keep the backing storage alive for as long as that reference is used. For example, a view of a local array can be read inside the function, but must not be returned. Use `@safe` with `-preview=dip1000` to check for escaping stack references.

Call arguments are evaluated before entering the adapter, even when the target parameter is `lazy`. For example, `bound(++count)` increments `count` even if the target ignores its argument. Use a direct call when you need D's lazy evaluation semantics.

Run `dub test :functional --skip-registry=all` to test the adapter independently. Run `dub run --root=examples/binding --skip-registry=all` for a [working example](../examples/binding/app.d) that reuses scratch buffers and checks quantiles, ESS and MCSE against direct calls.
