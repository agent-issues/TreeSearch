# Run with:
#   R -d "valgrind --tool=memcheck --leak-check=full" --vanilla < memcheck/tests.R
# Package must be installed first.
# Test the installed copy: the default, "source", rebuilds the package with
# pkgload, which cannot load compiled code in development versions of R.
testthat::test_local(load_package = "installed")
