# Un único comando:  make   (experimentos + tablas + gráficas)
PYTHON ?= python3

all: experimentos

experimentos:
	$(PYTHON) experimentos.py

clean:
	rm -rf resultados __pycache__

.PHONY: all experimentos clean
