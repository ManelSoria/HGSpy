[![Testsuite](https://github.com/ManelSoria/HGSpy/actions/workflows/run_examples.yml/badge.svg)](https://github.com/CalebFuster/HGSpy/actions)
[![License](https://img.shields.io/badge/license-GPL3-orange)](https://opensource.org/license/gpl-3-0/)

# HGSpy

This package aims to provide an **open source** and **comprehensive** approach to combustion
problems and further isentropic expansion using the *<span style="color:Aquamarine">NASA polynomials*
To do it, this module is separated into 3 parts: the [thermodynamic properties](#prop),
the [Algorithms](#alg) and [Other functionalities](#other).

This is the python implementation of the original HGS code in MATLAB that can be found [in Github](https://github.com/ManelSoria/HGS) or [MATLAB File Exchange](https://www.mathworks.com/matlabcentral/fileexchange/40862-hgs-chemical-equation-solver)

The original script is developed/maintained by 
[C. Fuster](https://www.linkedin.com/in/caleb-fuster-b6a566182/), 
[M. Soria](https://directori.upc.edu/directori/dadesPersona.jsp?id=1003031), 
[A. Miró](https://directori.upc.edu/directori/dadesPersona.jsp?id=1126813), 
et al.

<span style="color:Aquamarine">NASA polynomials</span> are downloaded from [Burcat mirrors link](https://respecth.elte.hu/burcat/THERM.DAT) check his [documentation](https://respecth.elte.hu/burcat/Introduction%202005_.pdf).

[Project documentation](https://manelsoria.github.io/HGSpy/) includes installation, worked examples and the MATLAB and Python API correspondence. [Documentation source](docs/source/index.rst).

## Deployment

A _Makefile_ is provided within the tool to automate the installation for easiness of use for the user. To install the tool simply create a virtual environment as stated below or use the system Python. Once this is done simply type:
```bash
make
```
This will install all the requirements and install the package to your active python. To uninstall simply use
```bash
make uninstall
```

The previous operations can be done one step at a time using
```bash
make requirements
```
to install the requirements and
```bash
make install
```
to install the tool. The targets `requirements_dev`, `requirements_build` and `requirements_docs`
install the requirements of each optional group, and `requirements_full` installs all of them.

### Virtual environment

The package can be installed in a Python virtual environement to avoid messing with the system Python installation.
Next, we will use [Conda](https://docs.conda.io/projects/conda/en/latest/index.html) for this purpose.
Assuming that Conda is already installed, we can create a virtual environment with a specific python version and name (`my_env`) using
```bash
conda create -n my_env python=3.8
```
The environment is placed in `~/.conda/envs/my_env`.
Next we activate it be able to install packages using `conda` itself or another Python package manager in the environment directory:
```bash
conda activate my_env
```
Then just follow the instructions as stated above.


## Modules

---
<h2 id="prop"> Thermodynamic properties </h2>

Thermodynamic properties are accessible  using 
<span style="color:tomato">*HGS.single()*</span> or <span style="color:tomato">*HGS.prop()*</span>
(see their own documentation using **<span style="color:grey">help()</span>**)


See the [API reference](docs/source/api.rst).



---
<h2 id="alg"> Algorithms </h2>

This module includes an equilibrium algorithm (<span style="color:tomato">*HGS.eq()*</span>), 
combustion algorithm (<span style="color:tomato">*HGS.Tp()*</span>) and
isentropic expansion algorithm (<span style="color:tomato">*HGS.isentropic()*</span>)
(see their own documentation using <span style="color:grey">**help()**</span>)


See the [API reference](docs/source/api.rst).

---
<h2 id="other"> Other functionalities</h2>

This module includes other functionalities to facilitate the user life. 
You can:

Update the database:

```python
import HGSpy as HGS
DOWNLOAD = False # Whether to rebuild or just download the database
INFO     = True  # Print information when downloading
db = HGS.data.download(download=DOWNLOAD,info=INFO)
db.save(HGS.HGSDATA)
```

Create/Erase your own mixtures:

```python
import HGSpy as HGS
db = HGS.HGSData.load()
db.add("NAME", ["species1", "species2",...], [20, 80,...])
db.subt("NAME")
db.save(HGS.HGSDATA)
```

And search and print info from a species:

```python
import HGSpy as HGS
HGS.find("NAME")
HGS.print_info("NAME")
```

