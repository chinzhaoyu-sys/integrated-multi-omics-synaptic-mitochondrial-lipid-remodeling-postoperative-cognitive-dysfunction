# CA1 Up ---------
process <- c("REACTOME_THE_CITRIC_ACID_TCA_CYCLE_AND_RESPIRATORY_ELECTRON_TRANSPORT",
             'REACTOME_PYRUVATE_METABOLISM_AND_CITRIC_ACID_TCA_CYCLE',
             'REACTOME_DISEASES_ASSOCIATED_WITH_GLYCOSAMINOGLYCAN_METABOLISM')
cols <- RColorBrewer::brewer.pal(3, 'Set2')
p1 <- CircoGenePath_full(enrich = en_ca1_up, diff = diff_ca1_up, gene_col = 'Gene', 
                         FC_col = 'FC', process = process, space = 0.02, gene.order = 'logFC',
                         gene.space = 0.25, gene.size = 3, ribbon.col = cols) + labs(title = 'CA1 UP')


pdf('figure/circo/enrich_circo_ca1_up.pdf', width = 3.7, height = 5)
print(p1)
dev.off()


# CA1 Down --------
process <- c('REACTOME_FOLDING_OF_ACTIN_BY_CCT_TRIC', 
             'MODY_HIPPOCAMPUS_NEONATAL', 
             'FU_INTERACT_WITH_ALKBH8', 
             'REACTOME_DEGRADATION_OF_BETA_CATENIN_BY_THE_DESTRUCTION_COMPLEX', 
             'KEGG_PROTEASOME')

cols <- RColorBrewer::brewer.pal(5, 'Set3')

p2 <- CircoGenePath_full(enrich = en_ca1_down, diff = diff_ca1_down, gene_col = 'Gene', 
                         FC_col = 'FC', process = process, space = 0.02, gene.order = 'logFC',
                         gene.space = 0.25, gene.size = 3, ribbon.col = cols) + labs(title = 'CA1 Down')

pdf('figure/circo/enrich_circo_ca1_down.pdf', width = 3.7, height = 5)
print(p2)
dev.off()


# AM UP --------
process <- c('KEGG_OXIDATIVE_PHOSPHORYLATION', 
             'KEGG_HUNTINGTONS_DISEASE', 
             'KEGG_PARKINSONS_DISEASE', 
             'KEGG_ALZHEIMERS_DISEASE')

cols <- RColorBrewer::brewer.pal(4, 'Set2')

p3 <- CircoGenePath_full(enrich = en_am_up, diff = diff_am_up, gene_col = 'Gene', 
                         FC_col = 'FC', process = process, space = 0.02, gene.order = 'logFC',
                         gene.space = 0.25, gene.size = 3, ribbon.col = cols) + labs(title = 'AM Up')

pdf('figure/circo/enrich_circo_am_up.pdf', width = 3.7, height = 5)
print(p3)
dev.off()


# AM Down --------
process <- c('REACTOME_EUKARYOTIC_TRANSLATION_INITIATION',
             'REACTOME_SIGNALING_BY_ROBO_RECEPTORS',
             'REACTOME_CELLULAR_RESPONSE_TO_STARVATION')

cols <- RColorBrewer::brewer.pal(3, 'Set3')

p4 <- CircoGenePath_full(enrich = en_am_down, diff = diff_am_down, gene_col = 'Gene', 
                         FC_col = 'FC', process = process, space = 0.02, gene.order = 'logFC',
                         gene.space = 0.25, gene.size = 3, ribbon.col = cols) + labs(title = 'AM Down')

pdf('figure/circo/enrich_circo_am_down.pdf', width = 3.7, height = 5)
print(p4)
dev.off()

# FRA Up --------
process <- c('REACTOME_L1CAM_INTERACTIONS', 
             'PID_ERBB1_DOWNSTREAM_PATHWAY', 
             'PID_PDGFRB_PATHWAY')

cols <- RColorBrewer::brewer.pal(3, 'Set2')

p5 <- CircoGenePath_full(enrich = en_fra_up, diff = diff_fra_up, gene_col = 'Gene', 
                         FC_col = 'FC', process = process, space = 0.02, gene.order = 'logFC',
                         gene.space = 0.25, gene.size = 3, ribbon.col = cols) + labs(title = 'FRA Up')

pdf('figure/circo/enrich_circo_fra_up.pdf', width = 3.7, height = 5)
print(p5)
dev.off()


# FRA Down --------
process <- c('REACTOME_DAG_AND_IP3_SIGNALING', 
             'REACTOME_FACTORS_INVOLVED_IN_MEGAKARYOCYTE_DEVELOPMENT_AND_PLATELET_PRODUCTION',
             'REACTOME_G_PROTEIN_MEDIATED_EVENTS', 
             'REACTOME_KINESINS')

cols <- RColorBrewer::brewer.pal(4, 'Set3')

p6 <- CircoGenePath_full(enrich = en_fra_down, diff = diff_fra_down, gene_col = 'Gene', 
                         FC_col = 'FC', process = process, space = 0.02, gene.order = 'logFC',
                         gene.space = 0.25, gene.size = 3, ribbon.col = cols) + labs(title = 'FRA Down')

pdf('figure/circo/enrich_circo_fra_down.pdf', width = 3.7, height = 5)
print(p6)
dev.off()

# CA1 -------
process_up <- c("REACTOME_THE_CITRIC_ACID_TCA_CYCLE_AND_RESPIRATORY_ELECTRON_TRANSPORT",
               'REACTOME_PYRUVATE_METABOLISM_AND_CITRIC_ACID_TCA_CYCLE',
               'REACTOME_DISEASES_ASSOCIATED_WITH_GLYCOSAMINOGLYCAN_METABOLISM')

process_down <- c('REACTOME_FOLDING_OF_ACTIN_BY_CCT_TRIC', 
                   'MODY_HIPPOCAMPUS_NEONATAL', 
                   'FU_INTERACT_WITH_ALKBH8', 
                   'REACTOME_DEGRADATION_OF_BETA_CATENIN_BY_THE_DESTRUCTION_COMPLEX', 
                   'KEGG_PROTEASOME')

up_ca1 <- subset(en_ca1_up,  Description %in% process_up)
down_ca1 <- subset(en_ca1_down,  Description %in% process_down)

p1 <- PlotGOBar.updown(up_ca1, down_ca1, show.cat.up = 3, show.cat.down = 5)
pdf('figure/barplot/enrich_bar_ca1.pdf', width = 15, height = 5)
print(p1)
dev.off()


# AM --------
process_up <- c('KEGG_OXIDATIVE_PHOSPHORYLATION', 
                 'KEGG_HUNTINGTONS_DISEASE', 
                 'KEGG_PARKINSONS_DISEASE', 
                 'KEGG_ALZHEIMERS_DISEASE')

process_down <- c('REACTOME_EUKARYOTIC_TRANSLATION_INITIATION',
                   'REACTOME_SIGNALING_BY_ROBO_RECEPTORS',
                   'REACTOME_CELLULAR_RESPONSE_TO_STARVATION')


up_am <- subset(en_am_up,  Description %in% process_up)
down_am <- subset(en_am_down,  Description %in% process_down)

p2 <- PlotGOBar.updown(up_am, down_am, show.cat.up = 4, show.cat.down = 3)
pdf('figure/barplot/enrich_bar_am.pdf', width = 15, height = 5)
print(p2)
dev.off()

# FRA --------
process_up <- c('REACTOME_L1CAM_INTERACTIONS', 
                 'PID_ERBB1_DOWNSTREAM_PATHWAY', 
                 'PID_PDGFRB_PATHWAY')

process_down <- c('REACTOME_DAG_AND_IP3_SIGNALING', 
                   'REACTOME_FACTORS_INVOLVED_IN_MEGAKARYOCYTE_DEVELOPMENT_AND_PLATELET_PRODUCTION',
                   'REACTOME_G_PROTEIN_MEDIATED_EVENTS', 
                   'REACTOME_KINESINS')


up_fra <- subset(en_fra_up,  Description %in% process_up)
down_fra <- subset(en_fra_down,  Description %in% process_down)

p3 <- PlotGOBar.updown(up_fra, down_fra, show.cat.up = 3, show.cat.down = 4)
pdf('figure/barplot/enrich_bar_fra.pdf', width = 15, height = 5)
print(p3)
dev.off()
