# ClinVar runtime

Both pipelines requested 72 workers for the same 1,718,906 labeled alleles. Legacy AAVC used an external wrapper. We compared its end-to-end runtime with v2 (CTE) first with caching disabled and then with a populated cache. Each configuration ran once. The warm run excludes the initial cache build.
