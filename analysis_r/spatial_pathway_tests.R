# CA1 ------
en_ca1_up <- EnrichmentAnalysis.msigdbr(gene = diff_ca1_up$Gene, species = 'Mus musculus'); en_ca1_up <- en_ca1_up@result
en_ca1_down <- EnrichmentAnalysis.msigdbr(gene = diff_ca1_down$Gene, species = 'Mus musculus'); en_ca1_down <- en_ca1_down@result

# AM --------
en_am_up <- EnrichmentAnalysis.msigdbr(gene = diff_am_up$Gene, species = 'Mus musculus'); en_am_up <- en_am_up@result
en_am_down <- EnrichmentAnalysis.msigdbr(gene = diff_am_down$Gene, species = 'Mus musculus'); en_am_down <- en_am_down@result

# FRA -------
en_fra_up <- EnrichmentAnalysis.msigdbr(gene = diff_fra_up$Gene, species = 'Mus musculus'); en_fra_up <- en_fra_up@result
en_fra_down <- EnrichmentAnalysis.msigdbr(gene = diff_fra_down$Gene, species = 'Mus musculus'); en_fra_down <- en_fra_down@result
