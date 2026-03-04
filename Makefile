gnuplot_scripts = cossin limits variances
python_targets = animation_walks limit_theorem closed_form plot_walks limiting_distribution

.DEFAULT_GOAL := help

.PHONY: help
help: ## Show available targets
	@grep -E '^[a-zA-Z_-]+:.*?## .*$$' $(MAKEFILE_LIST) | awk 'BEGIN {FS = ":.*?## "}; {printf "  %-25s %s\n", $$1, $$2}'

plot_all: clean $(gnuplot_scripts) ## Generate all publication figures
	python3 scripts/postprocess.py

all: $(python_targets) $(gnuplot_scripts) ## Run all Python and gnuplot targets

$(gnuplot_scripts): %:
	gnuplot scripts/$@.gp

.PHONY: cossin
cossin: ## Generate cos/sin gnuplot figure

.PHONY: limits
limits: ## Generate limiting distribution gnuplot figures

.PHONY: variances
variances: ## Generate variance gnuplot figures

# Explicit Python module targets
limit_theorem: ## Run limit theorem comparison
	python3 -m qrw.analytics.limit_theorem

closed_form: ## Run closed-form expression verification
	python3 -m qrw.analytics.closed_form

plot_walks: ## Generate walk variance plots and data tables
	python3 -m qrw.plotting.walks

limiting_distribution: ## Generate limiting distribution plots and data
	python3 -m qrw.plotting.distributions

animation_walks: ## Generate walk animation GIFs
	python3 -m qrw.animation.walks

clean: ## Remove generated figures from output/figures/
	rm -rf output/figures
	mkdir -p output/figures
