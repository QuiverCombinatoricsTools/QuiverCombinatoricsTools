<p align="center">
  <img src="logo.svg#gh-light-mode-only" width="300" alt="logo" />
  <img src="logo-dark.svg#gh-dark-mode-only" width="300" alt="logo" />
</p>
 

*QuiverCombinatoricsTools* is a [*SageMath*](https://www.sagemath.org/) package that adds combinatorial functions to *QuiverTools* to calculate symplectic leaves of quiver varieties. It adds on to the *QuiverTools* package written by [Pieter Belmans](https://pbelmans.ncag.info/), [Hans Franzen](https://math.uni-paderborn.de/ag/arbeitsgruppe-algebra/team/hans-franzen) and [Gianni Petrella](https://giannipetrella.eu/), as seen [here](https://sage.quiver.tools/) and [here](https://github.com/QuiverTools/QuiverTools). The website is hosted [here](https://github.com/QuiverCombinatoricsTools/quivercombinatoricstools.github.io).

# Authors

* Tudor-Ioan Caba (University of Edinburgh)
* [Mia Lam](https://ml975.user.srcf.net/) (University of Edinburgh)
* [Emanuel Roth](https://emanuel-roth.github.io/) (University of Edinburgh)

We were supervised by [Gwyn Bellamy](https://sites.google.com/view/gwynbellamy/home) (University of Glasgow), as part of an [AGQ](https://www.agq-cdt.org/) computing project. The project is licensed under the *MIT license*. We are open to improvements and suggestions.

# Instructions

To install it, make sure you have both QuiverTools and QuiverCombinatoricsTools
```
sage --pip install git+https://github.com/QuiverTools/QuiverTools.git
sage --pip install git+https://github.com/QuiverCombinatoricsTools/QuiverCombinatoricsTools.git
```
and then you can simply run
```
from quiver import *
from quivercombinatorics import *
```
to get started.

Alternatively, you can try it in your browser without installing anything: [launch the example notebook on Binder](https://mybinder.org/v2/gh/QuiverCombinatoricsTools/binder/HEAD?urlpath=lab/tree/example.ipynb) (the binder repository is [here](https://github.com/QuiverCombinatoricsTools/binder)). The notebook walks through the whole documentation.

[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/QuiverCombinatoricsTools/binder/HEAD?urlpath=lab/tree/example.ipynb)

# Documentation

You can read the documentation of *QuiverCombinatoricsTools* as:

* [a webpage](https://quivercombinatoricstools.github.io/)
* [a pdf](https://quivercombinatoricstools.github.io/_static/quivercombinatoricstools.pdf)

This builds on *QuiverTools*, and you can read the documentation of *QuiverTools* as:

* [a webpage](https://sage.quiver.tools)
* [a pdf](https://sage.quiver.tools/documentation.pdf)

# How to cite QuiverCombinatoricsTools

If you have used this code in any way, please consider citing it in the following way.
```
@software{quivercombinatoricstools,
  author = {Caba, Tudor-Ioan and Lam, Mia and Roth, Emanuel},
  title = {QuiverCombinatoricsTools},
  url = {https://quivercombinatoricstools.github.io},
}
```