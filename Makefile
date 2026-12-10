# Compile HGSpy
#   Compile with g++ or Intel C++ Compiler (/opt/intel/bin/icpc)
#   Compile with the most aggressive optimization setting (O3)
#   Use the most pedantic compiler settings: must compile with no warnings at all
#
# The user may override any desired internal variable by redefining it via command-line:
#   make CXX=g++ [...]
#   make OPTL=-O2 [...]
#   make FLAGS="-Wall -g" [...]
#
# Caleb Fuster, Arnau Miro, Manel Soria
# UPC - ESEIAAT

# Compilers
#
# Automatically detect if the intel compilers are installed and use
# them, otherwise default to the GNU compilers
PYTHON = python
PIP    = pip

# One rule to compile them all, one rule to find them,
# One rule to bring them all and in the compiler link them.
all: install_dev
	@echo ""
	@echo "HGSpy deployed successfully"


# Requirements
#
requirements:
	@${PIP} install -r requirements.txt

requirements_dev:
	@${PIP} install -r requirements_dev.txt

requirements_build:
	@${PIP} install -r requirements_build.txt

requirements_docs:
	@${PIP} install -r requirements_docs.txt

requirements_full: requirements requirements_dev requirements_build requirements_docs


# Python
#
install: 
	@${PIP} install .

install_dev: 
	@${PIP} install -e .[dev]

package-build:
	@${PYTHON} -m build


# Clean
#
clean:
	-@cd HGSpy; rm -rf __pycache__
uninstall: clean
	-@${PIP} uninstall HGSpy
	-@rm -rf HGSpy.egg-info