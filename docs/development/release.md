# Making a release

1. Merge every open pull request into `dev`. The version is in `nextflow.config`, `CITATION.cff` and `.nf-core.yml`; change it with `dev/nfdev exec nf-core pipelines bump-version <version>`.
2. Close the section of the version in `CHANGELOG.md` with the date of the release, and set the same date in `CITATION.cff`.
3. Copy the description of the README into the RO-Crate: `dev/nfdev lint` writes an updated `ro-crate-metadata.json` in its export folder `NFDEV_OUT_ROOT/tests/lint/<time>/`.
4. Run the release lint on that folder: `dev/nfdev exec nf-core pipelines lint --release --dir <folder>`.
5. Run the pipeline test on real arrays: `dev/nfdev test tests/default.nf.test --profile test,docker`. Pull requests into `dev` run only the tests tagged `fast`, so this test has not seen the changes yet.
6. Open a pull request from `dev` to `main`. CI runs every test with Docker, on the oldest supported and the latest Nextflow. It does not run conda and Singularity: before the release, run the pipeline once with `dev/nfdev --engine conda` and `--engine apptainer` and compare the tables with those of Docker (`dev/compare_runs.py`).
7. Before the merge, read the result of every test job on the latest Nextflow. A failure there does not fail the job, so the check is green. The log of each job has a line that says `SUCCESS` or `FAILURE` and the number of tests:

   ```bash
   gh run view <run id> --log | grep -E "Executed [0-9]+ tests"
   ```

8. After the merge, create the GitHub release from `main`. The tag is the version without a prefix, for example `1.1.2`.
9. Replace the version and the Zenodo DOI in `README.md`, `CITATION.cff` and `CITATIONS.md` with those of the new release. Only the latest version is listed.
10. Start the next version on `dev` with a new section in `CHANGELOG.md`.

Released versions read their test data from the branch `test-datasets`, so files that a test reads are never changed or deleted there.
