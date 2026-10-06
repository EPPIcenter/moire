md:
		Rscript -e "devtools::build_readme()"

site: md
		Rscript -e "pkgdown::init_site(); pkgdown::build_site()"

check:
		Rscript -e "devtools::check()"

clean:
		Rscript -e "devtools::clean_dll()"

checkfast:
		Rscript -e "devtools::check(build_args = '--no-build-vignettes')"

test:
		Rscript -e "devtools::test()"

# The suite plus the recovery tests (minutes each); run after changing a move.
test-slow:
		MOIRE_SLOW_TESTS=true Rscript -e "devtools::test()"

# One test file: make test-file F=populations runs tests/testthat/test-populations.R
test-file:
		Rscript -e "devtools::test(filter = '$(F)')"

rebuild: clean install

doc:
		Rscript -e "devtools::document()"

build:
		Rscript -e "devtools::build()"

install:
		Rscript -e "devtools::install()"

builddata: install
		Rscript "data-raw/mcmc_results.R"

buildfast:
		Rscript -e "devtools::build(vignettes = FALSE)"

style:
		Rscript -e "styler::style_pkg()"

pr: clean doc style check site
