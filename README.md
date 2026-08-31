# Pantera: A Toolbox for Cantera in Python

Pantera is a toolbox for using and extending [Cantera](https://cantera.org/) with Python.

Pantera is beta software. Pantera is _not_ a finished product!

## What is Cantera?

Cantera is an object-oriented toolkit for chemical kinetics.

It handles all sorts of thermochemistry stuff — everything from physical properties
to reaction rates to reactors and ordinary differential equation integrators.

Link: [Cantera project home](https://cantera.org/)

## What is Pantera?

Pantera (yes, like the metal band) is a set of programmer tools for people using Cantera in Python.

Cantera is an extremely useful library. This Python module makes it even more useful,
by providing some functionality commonly used in engineering calculations, and by giving
you ideas about how you can extend Cantera for your own uses.

# Installing Pantera

Pantera targets Python 3.9+ and Cantera 3.0+.

## Dependencies

Required:
* cantera >= 3.0
* numpy

Optional:
* matplotlib

## Installing

Install with pip:

```
pip install -e .
```

Then import pantera like any other library:

```python
import pantera as pt
```

# What's in the Pantera Library?

## Pantera Core

The core of the Pantera library is the source code in the ```pantera``` directory.
This is divided into various sub-modules.

You can explore the various submodules of Pantera at the [Pantera core source code README.md file](pantera/README.md).

## Tests

The Pantera library uses pytest as the unit testing framework.
The ```tests``` directory contains pytest tests that cover various parts of the Pantera library.

# Getting Started

You can import the pantera library into Python like this:

```python
import pantera as pt
```

Once that import statement is working, you can explore the various submodules of Pantera at the
[Pantera core source code README.md file](pantera/README.md).
