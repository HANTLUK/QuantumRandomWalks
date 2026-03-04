gnuplot_scripts = cossin limits variances
python_targets = animation_walks limit_theorem closed_form plot_walks limiting_distribution

plot_all: clean $(gnuplot_scripts)
	python3 scripts/postprocess.py

all: $(python_targets) $(gnuplot_scripts)

$(gnuplot_scripts): %:
	gnuplot scripts/$@.gp

# Explicit Python module targets
limit_theorem:
	python3 -m qrw.analytics.limit_theorem

closed_form:
	python3 -m qrw.analytics.closed_form

plot_walks:
	python3 -m qrw.plotting.walks

limiting_distribution:
	python3 -m qrw.plotting.distributions

animation_walks:
	python3 -m qrw.animation.walks

clean:
	rm -rf output/figures
	mkdir -p output/figures
