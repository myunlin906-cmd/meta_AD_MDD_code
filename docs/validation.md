# Public preview validation

The packaged synthetic demonstration was run with Python 3.12.14 and 3.14.0, using numpy 2.3.5, pandas 2.3.3, scipy 1.16.3 and scikit-learn 1.7.2. Both simulated response groups completed three-component PLS with 50 response-label permutations and a 100-resample paired-cluster gene-weight bootstrap.

Nine numerical helper functions were compared with the source analysis code and had identical abstract syntax. The bootstrap computation was additionally compared on the same synthetic inputs and random seed; numerical outputs matched exactly after renaming the response-group column. Input filenames, dimension checks, group selection and demonstration defaults were generalised in the public adapter.

The public validator passed and rejected an unexpected study-table file inserted into a separate test fixture. The uploader preflight passed in Windows PowerShell 5.1 and rejected the complete-study repository as a destination before making a network request. No private Git history was imported and no remote repository was created or updated during these tests.

These checks establish executable examples and the intended publication boundary. They do not validate biological findings, provide a spatial null model or guarantee that publicly visible code cannot be reused.
