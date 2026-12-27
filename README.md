# Test data of bhagesh-h/methylarray

This branch holds the data that the tests of the pipeline read. It has no pipeline code, and the pipeline branches have no test data.

- `pipeline/`: samplesheets, model file and phenotype tables of the `test` and `test_full` profiles and of the pipeline tests. The arrays are public EPIC v2 blood samples from GEO [GSE286313](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286313); the samplesheets link to the files on the GEO server.
- `modules/<tool>/<subtool>/`: inputs of the module tests. They are simulated or are small parts of the public arrays. The `make_fixture` script of a folder builds its files and describes what was planted in them.

## Who reads it

- The `test` and `test_full` profiles read `pipeline/` over HTTPS, from `--pipelines_testdata_base_path`.
- The module tests download the branch once per test run (`tests/lib/TestData.groovy` on the pipeline branches). Set `NFT_TESTDATA` to a local checkout to use that instead.

## Changing it

Released versions of the pipeline read this branch too. Add new files, or new versions of a file under a new name; do not change the values of a file that a test reads, and do not delete it. Push the data before the pull request that needs it.

Never add data of a study that is not public.
