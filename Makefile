gnuplot_files = gnuplot_cossin gnuplot_limits gnuplot_variances
python_targets = animation_walks limit_theorem closed_form plot_walks limiting_distribution

plot_all: clean $(gnuplot_files)
	bash plot_names.sh

all: $(python_targets) $(gnuplot_files)

$(gnuplot_files): %:
	gnuplot $@.gp

# Explicit Python module targets — updated as modules migrate to qrw/
# Core layer (migrated in 03-01)
# (no Makefile targets needed — these are library modules, not output producers)

# Analytics layer (will be updated in 03-02)
limit_theorem:
	python3 -m qrw.analytics.limit_theorem

closed_form:
	python3 -m qrw.analytics.closed_form

# Plotting layer (will be updated in 03-03)
plot_walks:
	python3 -m qrw.plotting.walks

# Output layer (will be updated in 03-03/03-04)
limiting_distribution:
	python3 -m qrw.plotting.distributions

animation_walks:
	python3 -m qrw.animation.walks

clean:
	rm -rf Figures
	mkdir Figures
