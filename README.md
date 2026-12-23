# StructuralIdentifiability.jl

[![Join the chat at https://julialang.zulipchat.com #sciml-bridged](https://img.shields.io/static/v1?label=Zulip&message=chat&color=9558b2&labelColor=389826)](https://julialang.zulipchat.com/#narrow/stream/279055-sciml-bridged)
[![Global Docs](https://img.shields.io/badge/docs-SciML-blue.svg)](https://docs.sciml.ai/StructuralIdentifiability/stable/)

[![codecov](https://codecov.io/gh/SciML/StructuralIdentifiability.jl/branch/master/graph/badge.svg)](https://codecov.io/gh/SciML/StructuralIdentifiability.jl)
[![Build Status](https://github.com/SciML/StructuralIdentifiability.jl/actions/workflows/Tests.yml/badge.svg)](https://github.com/SciML/StructuralIdentifiability.jl/actions/workflows/Tests.yml)

[![ColPrac: Contributor's Guide on Collaborative Practices for Community Packages](https://img.shields.io/badge/ColPrac-Contributor%27s%20Guide-blueviolet)](https://github.com/SciML/ColPrac)
[![SciML Code Style](https://img.shields.io/static/v1?label=code%20style&message=SciML&color=9558b2&labelColor=389826)](https://github.com/SciML/SciMLStyle)

## About

`StructuralIdentifiability.jl` is a Julia package for assessing structural identifiability and observability of parametric ODE models, both local and global.
This includes computation of identifiable functions of states and parameters. The package also offers functionality to assess local identifiability
in discrete-time models.
For an introduction to structural identifiability, we refer to [[3]](#review).

## How to install

The package can be installed from this repository by

```julia
using Pkg
Pkg.add("StructuralIdentifiability")
```

## Tutorials and Documentation

For information on using the package,
[see the stable documentation](https://sciml.github.io/StructuralIdentifiability.jl/stable/). Use the
[in-development documentation](https://sciml.github.io/StructuralIdentifiability.jl/dev/) for the version of
the documentation, which contains the unreleased features.
We would like to point out a tutorial paper [[2]](#epidem) describing some of the functionality
(identifiability assessment and finding identifiable functions)
in the context of epidemiological modeling (tested with the version 0.5.15 of the package).

## How to use

The package can be loaded by `using StructuralIdentifiability`.

### Defining a system

A parametric ODE system in the state-space from can be defined by the `@ODEmodel` macro:

```julia
ode = @ODEmodel(
    x1'(t) = -(a01 + a21) * x1(t) + a12 * x2(t) + u(t),
    x2'(t) = a21 * x1(t) - a12 * x2(t) - x3(t) / b,
    x3'(t) = x3(t),
    y(t) = x2(t)
)
```

In this example:

  - `x1(t), x2(t), x3(t)` are the **state variables**, they defined the state of the system and are assumed to be unknown;
  - `u(t)` is the **input/control variable** which is assumed to be known and generic (exciting) enough;
  - `y(t)` is the **output variable** which is assumed to be observed in the experiments and, thus, known;
  - `a01, a21, a12, b` are unknown scalar **parameters**.

Note that there may be multiple inputs and outputs.

### Assessing identifiability

The identifiability of the parameters in the model can be assessed by the `assess_identifiability` function as follows

```julia
assess_identifiability(ode)
```

The returned value is a dictionary from the parameter of the model to one of the symbols

  - `:globally` meaning that the parameter is globally identifiable
  - `:locally` meaning that the parameter is locally but not globally identifiable
  - `:nonidentifiable` meaning that the parameter is not identifiable even locally.

For example, for the `ode` defined above, it will be

```
OrderedDict{Any, Symbol} with 7 entries:
  x1(t) => :locally
  x2(t) => :globally
  x3(t) => :nonidentifiable
  a01   => :locally
  a12   => :locally
  a21   => :globally
  b     => :nonidentifiable
```

If one is interested in the identifiability of particular functions of the parameter, one can pass a list of them as a second argument:

```julia
assess_identifiability(ode, funcs_to_check = [a01 + a12, a01 * a12])
```

This will return:

```
OrderedDict{Any, Symbol} with 2 entries:
  a01 + a12 => :globally
  a01*a12   => :globally
```

### Finding identifiable functions

In the example above, we saw that, while some parameters may be not globally identifiable, appropriate functions of them (such as `a01 + a12` and `a01 * a12`)
can be still identifiable. However, it may be not so easy to guess these functions (even in this example). Good news is that this is not needed!
Function `find_identifiable_functions` can find generators of all identifiable functions of a given model. For instance:

```julia
find_identifiable_functions(ode)
```

will return

```
3-element Vector{AbstractAlgebra.Generic.Frac{Nemo.QQMPolyRingElem}}:
 a21
 a01*a12
 a01 + a12
```

which are exactly the identifiable functions we have found before. Furthermore, by specifying `with_states = true`, one can compute the generating set for
all identifiable functions of parameters and states (in other words, all observable functions, also known as the observation field):

```julia
find_identifiable_functions(ode, with_states = true)
```

This will return

```
6-element Vector{AbstractAlgebra.Generic.Frac{Nemo.QQMPolyRingElem}}:
 x2(t)
 a21
 a01*a12
 a01 + a12
 x3(t)//(a12*b + a21*b + b)
 (-x1(t)*a21*b + x2(t)*a12*b + x2(t)*a21*b + x2(t)*b + x3(t))//(a21*b)
```

### Assessing local identifiability

Local identifiability can be assessed efficiently even for the models for which global identifiability analysis is out of reach.
To this end, the package implements the algorithm by Sedoglavic [[4]](#local).
It can be used via the `assess_local_identifiability` function, for example:

```julia
assess_local_identifiability(ode)
```

The returned value is a dictionary from parameters and state variables to `1` (is locally identifiable/observable) and `0` (not identifiable/observable) values. In our example:

```
OrderedDict{Any, Bool} with 7 entries:
  x1(t) => 1
  x2(t) => 1
  x3(t) => 0
  a01   => 1
  a12   => 1
  a21   => 1
  b     => 0
```

As for `assess_identifiability`, one can assess local identifiability of arbitrary rational functions in the parameters (and also states) by providing a list of such functions as the second argument.

**Remark** The algorithms we used are randomized, the default probability of the correctness of the result is 99%, one can change it by changing the value of a keyword argument `p` to any real number between 0 and 1, for example:

```julia
# probability of correctness 99.9%
assess_identifiability(ode; p = 0.999)
```

## Contacts

Maintained by Gleb Pogudin ([gleb.pogudin@polytechnique.edu](mailto:gleb.pogudin@polytechnique.edu))

## References

<a id="global">[1]</a>
Ruiwen Dong, Christian Goodbrake, Heather Harrington, and Gleb Pogudin,
[*Differential Elimination for Dynamical Models via Projections with Applications to Structural Identifiability*](https://arxiv.org/abs/2111.00991),
SIAM Journal on Applied Algebra and Geometry, 2023.

<a id="epidem">[2]</a>
Yuganthi R. Liyanage, Omar Saucedo, Necibe Tuncer, and Gerardo Chowell,
[*A Tutorial on Structural Identifiability of Epidemic Models Using StructuralIdentifiability.jl*](https://arxiv.org/abs/2505.10517),
Bulletin of Mathematical Biology, 2026.

<a id="review">[3]</a>
Hongyu Miao, Xiaohua Xia, Alan S. Perelson, and Hulin Wu,
[*On Identifiability of Nonlinear ODE Models and Applications in Viral Dynamics*](https://doi.org/10.1137/090757009),
SIAM Review, 2011.

<a id="local">[4]</a>
Alexandre Sedoglavic,
[*A probabilistic algorithm to test local algebraic observability in polynomial time*](https://doi.org/10.1006/jsco.2002.0532),
Journal of Symbolic Computation, 2002.

<a id="observation">[5]</a>
Alexander Demin, Gleb Pogudin, and Christopher Rackauckas,
[*Observable functions of rational ODE models and how to find them*](https://arxiv.org/abs/2609.06134),
arXiv preprint arXiv:2609.06134, 2026.
