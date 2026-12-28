#!/usr/bin/env bash
# changed_files
#
# Prints the files that the last commit changed (for a pull request: all its
# changes), one per line, for nf-test --related-tests. nf-test follows only the
# include statements of Nextflow files, so it finds no test for the script
# templates of a module. A changed, new or deleted template stands for the
# main.nf of its module.

changed_files() {
    git diff --name-only --no-renames HEAD^ HEAD \
        | sed -E 's#^(modules/.+)/templates/.+$#\1/main.nf#' \
        | sort -u
}
