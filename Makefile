# Reproducible verification Makefile for:
# Universal Existence, Simplicity, and Uniqueness of the MSTB Two-Component Kink
# Shape Mode for Every Coupling sigma in (0, 1)

PYTHON  := python3

.PHONY: all sympy-self-test benchmarks verify-lean figures pdfs check-sums verify

all: sympy-self-test verify-lean figures

sympy-self-test:
	$(PYTHON) -B code/verify_mstb_tk2.py --sympy-only > results/sympy_exact.txt
	$(PYTHON) -B code/verify_mstb_tk2.py --self-test > results/sympy_and_sabotage.txt

benchmarks:
	$(PYTHON) -B code/verify_mstb_tk2.py --all > results/verify_all.txt

verify-lean:
	cd lean && lake build && lake env leanchecker MstbTk2 && lake env lean AxiomsCheck.lean

figures:
	$(PYTHON) -B figures/make_figures.py

pdfs:
	MDTEXPDF_TOOL_ONLY=1 mdtexpdf convert --read-metadata --lint=report paper.md mstb-tk2-kink-unique-shape-mode.pdf
	cd intro && MDTEXPDF_TOOL_ONLY=1 mdtexpdf convert --read-metadata --lint=report intro.md intro.pdf

check-sums:
	sha256sum -c results/SHA256SUMS

verify:
	bash verify.sh
