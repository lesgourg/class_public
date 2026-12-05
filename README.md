# CLASS: Cosmic Linear Anisotropy Solving System

Authors: Julien Lesgourgues, Thomas Tram, Nils Schoeneberg

with several major inputs from other people, especially Benjamin
Audren, Simon Prunet, Jesus Torrado, Miguel Zumalacarregui, Francesco
Montanari, Deanna Hooper, Samuel Brieden, Daniel Meinert, Matteo Lucca,
Nicolas Becker, Cyril Pitrou, Christian Radermacher, Fynn Janssen, etc.

License: LGPLv3

For download and information, see <http://class-code.net>

## Getting started

(the information below can also be found on the webpage, just below
the download button)

- Download the code from the webpage and unpack the archive
  (`tar -zxvf class_vx.y.z.tar.gz`), or clone it from
  <https://github.com/lesgourg/class_public>.
- Go to the class directory: `cd class/` or `cd class_public/` or `cd class_vx.y.z/`
- Follow the instructions below for the C code and/or the Python module.

## C code

If you are interested in using the C code, compile with

```sh
make clean; make class
```

You can usually speed up compilation with the option `-j`:

```sh
make -j class
```

If the first compilation attempt fails, you may need to
manually set the options in the Makefile (such as the C compiler `CC`,
the C++ compiler `CXX`, or its options `CXXSTD`). One quick way to do it
is on the command line, e.g.

```sh
CC=/path/to/a/specific/compiler PYTHON=python3 make -j
```

Usually the compiler should be auto-detected. You can also use it for
the pip installation, such as for example

```sh
CC=gcc-14 CXX=g++-14 pip install .
```

Many more details on the CLASS compilation are given on the wiki page
<https://github.com/lesgourg/class_public/wiki/Installation>.

To check that the code runs, type:

```sh
./class explanatory.ini
```

The C code writes results in files which can be quickly plotted with
the Class Plotting Utility `CPU.py`. Type

```sh
python CPU.py --help
```

for usage and options.

The `explanatory.ini` file is THE reference input file, containing and
explaining the use of all possible input parameters. We recommend to
read it, to keep it unchanged (for future reference), and to create
for your own purposes some shorter input files, containing only the
input lines which are useful for you. Input files must have a `.ini`
extension. We provide an example of an input file containing a
selection of the most used parameters, `default.ini`, that you may use as a
starting point.

If you want to play with the precision/speed of the code, you can use
one of the provided precision files (e.g. `cl_permille.pre`) or modify
one of them, and run with two input files, for instance:

```sh
./class test.ini cl_permille.pre
```

The `.pre` files are supposed to specify the precision parameters for
which you don't want to keep default values. If you find it more
convenient, you can pass these precision parameter values in your `.ini`
file instead of an additional `.pre` file.

The automatically-generated documentation is located in
`doc/manual/CLASS_MANUAL.pdf`. Its HTML version is on the CLASS webpage, or in
`doc/manual/html/index.html` after you run `cd doc/input; ./make1.sh` (this
needs doxygen).

On top of that, if you wish to modify the code, you will find lots of
comments directly in the files.

## Python module classy

To use CLASS from Python, or Jupyter notebooks, or from the Monte
Python parameter extraction code, you need to compile its Python
module `classy`:

```sh
pip install .
```

or `pip3 install .`, or equivalently `make -j` or `make -j all`.
Note that this builds your own version of the module locally, unlike

```sh
pip install classy
```

which only fetches the latest master branch version from PyPI.

The documentation of classy is in <https://class-code.readthedocs.io>.

If you wish to use the old version of the classy module,
maintained until v3.4.3, you need to edit the file `setup.py` and
comment/uncomment some lines following the instructions there.

## Using the code

You can use CLASS freely, provided that in your publications, you cite
at least the paper [CLASS II: Approximation schemes](https://arxiv.org/abs/1104.2933).
Feel free to cite more CLASS papers!

## Support

To get support, please open a new issue on
<https://github.com/lesgourg/class_public/issues>.
