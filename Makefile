.PHONY: test unit smoke isolation
test: unit smoke
unit:
	python3 -m unittest discover -s scripts
	python3 -m unittest discover -s tests
smoke:
	bash tests/nextflow_smoke.sh
	bash tests/deeper_smoke.sh
isolation:
	bash tests/isolation.sh
