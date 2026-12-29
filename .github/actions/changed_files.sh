#!/usr/bin/env bash
# changed_files
#
# Prints the files that the last commit changed (for a pull request: all its
# changes), one per line, for nf-test --related-tests. nf-test follows only the
# include statements of Nextflow files, so it finds no test for the script
# templates of a module. A changed, new or deleted template stands for the
# main.nf of its module.
#
# nf-test also follows only a few levels of include statements: from a module it
# finds the tests of the module and of its subworkflow, but not the test that runs
# the steps after the preprocessing together. A change of any step adds that test
# (analysis_report.nf); it is not tagged "fast", so it runs for pull requests into main.

changed_files() {
    git diff --name-only --no-renames HEAD^ HEAD \
        | sed -E 's#^(modules/.+)/templates/.+$#\1/main.nf#' \
        | awk '{ print } /^(modules|subworkflows)\/local\// && !/\/tests\// { step = 1 }
               END { if (step) print "subworkflows/local/analysis/tests/analysis_report.nf" }' \
        | sort -u
}
