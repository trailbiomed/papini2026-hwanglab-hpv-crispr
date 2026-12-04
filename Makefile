SHELL := /usr/bin/env bash
.DEFAULT_GOAL := help

# Rendered notebooks are a convenience view of committed figures, not an artifact to commit.
NOTEBOOK_OUT ?= ./notebooks/rendered

.PHONY: help
help: ## Show this help
	@grep -hE '^[a-zA-Z_-]+:.*?## ' $(MAKEFILE_LIST) | awk 'BEGIN {FS = ":.*?## "}; {printf "  \033[36m%-16s\033[0m %s\n", $$1, $$2}'

.PHONY: bootstrap
bootstrap: ## Install the environment
	uv sync

.PHONY: sync
sync: ## Re-resolve dependencies
	uv sync

.PHONY: lint
lint: ## Ruff
	uv run ruff check .

.PHONY: format
format: ## Ruff format
	uv run ruff format .

.PHONY: typecheck
typecheck: ## Pyright
	uv run pyright

.PHONY: test
test: ## Pytest
	uv run pytest

.PHONY: ci
ci: lint typecheck test ## Everything CI runs

.PHONY: figures
figures: ## Rebuild every figure and table from committed data
	@shopt -s nullglob; \
	scripts=(scripts/analysis/*.py); \
	if [ $${#scripts[@]} -eq 0 ]; then echo "no analysis scripts yet"; exit 0; fi; \
	for script in "$${scripts[@]}"; do \
		echo "== $$script"; \
		uv run python "$$script" || exit 1; \
	done

.PHONY: data
data: ## Re-fetch the pinned public references. Needs network, no credentials.
	uv run --extra fetch python scripts/fetch_reference.py

# Authors only. The screens come from a private producer store; a reader checks their committed
# bytes with `make test`, which re-hashes them against PROVENANCE.json offline.
.PHONY: data-screens
data-screens: ## Authors only: re-mirror the screens. Needs PRODUCER_BUCKET and AWS credentials.
	uv run --extra fetch python scripts/fetch_screens.py

.PHONY: embeddings
embeddings: ## Embed the hits' annotation texts with the pinned model. Downloads model weights.
	uv run --extra embed python scripts/fetch_embeddings.py

.PHONY: data-check
data-check: ## Re-fetch the references and fail if the committed bytes changed. No credentials.
	@git ls-files --error-unmatch data >/dev/null 2>&1 \
		|| { echo "ERROR: data/ is not tracked yet, so there is nothing to diff against."; \
		     echo "       Commit it first; until then 'make test' re-hashes it against PROVENANCE.json."; exit 1; }
	$(MAKE) data
	@changed="$$(git status --porcelain data)"; \
	if [ -n "$$changed" ]; then echo "$$changed"; \
		echo "ERROR: re-fetching changed or added committed data. Reconcile PROVENANCE.json."; exit 1; fi

# A rebuild must reproduce what the committed figures show, and the committed set of files.
# `git status`, not `git diff`: a figure the rebuild writes and nobody committed is as much a
# mismatch as a changed one, and `git diff` cannot see it. An edited PDF alone is reported, not
# failed: only the PDF records the last digits of computed coordinates, which move with the CPU's
# BLAS kernel. A PNG passes within rendering-noise tolerance (hpvfxg.figures.compare); tables,
# captions and methods are exact.
.PHONY: figures-check
figures-check: ## Rebuild figures, tables and text; fail if a PNG, a table, a caption, a notice or the file set changed
	@$(MAKE) --no-print-directory figures
	uv run python scripts/check_figures.py

.PHONY: notebooks
notebooks: ## Export the review notebooks to HTML
	@shopt -s nullglob; \
	books=(notebooks/*.py); \
	if [ $${#books[@]} -eq 0 ]; then echo "no notebooks yet"; exit 0; fi; \
	mkdir -p $(NOTEBOOK_OUT); \
	for book in "$${books[@]}"; do \
		name=$$(basename "$$book" .py); \
		echo "== $$book"; \
		uv run marimo export html "$$book" -o "$(NOTEBOOK_OUT)/$$name.html" --no-include-code || exit 1; \
	done

.PHONY: clean
clean: ## Remove rendered figures and tables
	rm -rf figures/output/* tables/*

# Authors' private targets (OpenSpec, public export). Absent from the public repository.
-include release/authors.mk
