.PHONY: all analysis notebook test
all: analysis notebook test
analysis:
	python scripts/run_analysis.py
notebook:
	jupyter nbconvert --to notebook --execute --inplace notebooks/FUS_P525L_motoneuron_DE.ipynb
test:
	pytest -q
