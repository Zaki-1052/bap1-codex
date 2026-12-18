<!-- investigations/ring_dna/earlier/README.md -->
# Invalid first fitted contrasts

Do not use the first version for scientific conclusions. The [first driver](../../../logs/ring_summits.log) completed, but the adult genotype effect was not the mean of the two batch-specific effects. At RING1B gains, the printed estimate was −4.21 points even though the batches were −4.50 and −4.53.

I had inadvertently applied the 50% sex and adult batch contributions used for a marginal *level* to the fitted genotype *difference* as well. The printed group means, batch effects, individual summit estimates, chromosome summaries, cortical means, and developmental contrasts within each genotype did not use this formula. The P12 and adult effect estimates with their standard errors, and the direct difference between those two effects, were incorrect. These archived tables are diagnostic material only.

The [corrected estimator](../cross.py) sets the two covariate contributions to zero in the difference and explicitly verifies four identities against group means and both batches. I searched the other Python implementations for this construction. Only this newly written script used it. The [new log](../../../logs/ring_summits_corrected.log) and [tables](../results/cross_lab.tsv.gz) supersede this run. The first attempt to read the regenerated peak table while it was being written gave a gzip EOF. The completed file passed gzip validation and was read without error.
