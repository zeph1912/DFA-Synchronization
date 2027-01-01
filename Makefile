PYTHON ?= python3
CXX ?= g++
export CXX
export PYTHONOPTIMIZE :=

SUITES := tests binary4 reps5 exact5 sampler packing generators

.PHONY: check full $(SUITES)
check:
	$(PYTHON) -B -m checks.smoke
full: check $(SUITES)
	@echo "All archived outputs reproduced."
$(SUITES):
	$(PYTHON) -B verify.py $@
