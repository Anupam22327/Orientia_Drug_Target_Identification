# Limitations

* A DEG match is sequence similarity to a gene reported essential in another
  organism. It does not show essentiality in *Orientia*.
* Passing the human screen does not mean absence of human homology: distant or
  partial homologs fall below thresholds. No selectivity or safety is implied.
* The human hit table mixes reviewed and unreviewed entries; search parameters
  (including any hit limit) are unknown.
* Only single-copy core orthogroups were taken forward; targets in multi-copy or
  accessory orthogroups are not assessed.
* Proteome completeness and independence are not established: protein counts range
  from 917 to 4,151, one file carries `MAG:` annotations, and strain identity is
  unspecified for files 8-20. No BUSCO or similar assessment was done.
* Many proteins are not in any listed orthogroup; the unassigned-genes table was
  not supplied.
* No druggability, structure, localisation, pathway, gut-microbiome or
  experimental analysis was performed.
* Some DEG organism fields contain an accession (`NC_003062`) instead of a name;
  they are kept as supplied.
