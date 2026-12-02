############################################################################
################################ R FUNCTION ################################
############################################################################
#Author: Willian T.A.F. Silva (willian.silva@evobiolab.com).
############################################################################

calculate_allelefreq<-function(MATRIX_GENOTYPES, #Data frame of genotypes with SNPs per row (1st column is SNP ID) and samples per column.
                               VECTOR_SNPS, #Vector of SNP IDs.
                               VECTOR_SAMPLES, #Vector of samples.
                               RELATIVEFREQUENCY=TRUE){  #If true, the function will output relative frequencies instead of raw counts.
  
  #Load libraries.
  library(dplyr)
  library(tidyverse)
  library(data.table)
  #library(gtools)
  
  #Transform phased genotypes into unphased genotypes.
  colnames(MATRIX_GENOTYPES[,1])<-"SNP"
  MATRIX_GENOTYPES_TMP<-MATRIX_GENOTYPES %>%
    filter(SNP %in% VECTOR_SNPS) %>%
    dplyr::select(all_of(c("SNP",VECTOR_SAMPLES)))
  DATA_GENOTYPES<-data.frame(lapply(MATRIX_GENOTYPES_TMP,function(x){
    x<-gsub("\\|","/",x)
    x<-gsub("C/A","A/C",x)
    x<-gsub("G/A","A/G",x)
    x<-gsub("T/A","A/T",x)
    x<-gsub("G/C","C/G",x)
    x<-gsub("T/C","C/T",x)
    gsub("T/G","G/T",x)}))
  rownames(DATA_GENOTYPES)<-DATA_GENOTYPES[,1]
  
  #Count samples per genotype.
  #GENOTYPES_COUNTS<-data.frame(SNP=DATA_GENOTYPES[,1],
  #                             AA=rowSums(DATA_GENOTYPES=="A/A"),
  #                             AC=rowSums(DATA_GENOTYPES=="A/C"),
  #                             AG=rowSums(DATA_GENOTYPES=="A/G"),
  #                             AT=rowSums(DATA_GENOTYPES=="A/T"),
  #                             CC=rowSums(DATA_GENOTYPES=="C/C"),
  #                             CG=rowSums(DATA_GENOTYPES=="C/G"),
  #                             CT=rowSums(DATA_GENOTYPES=="C/T"),
  #                             GG=rowSums(DATA_GENOTYPES=="G/G"),
  #                             GT=rowSums(DATA_GENOTYPES=="G/T"),
  #                             TT=rowSums(DATA_GENOTYPES=="T/T"),
  #                             MISSING=rowSums(DATA_GENOTYPES=="./."))
  #GENOTYPES_COUNTS$N_Samples<-rowSums(GENOTYPES_COUNTS[,2:12])
  #GENOTYPES_COUNTS$N_Genotypes<-rowSums(GENOTYPES_COUNTS[,2:12]>0)
  
  #Count samples per allele.
  if(RELATIVEFREQUENCY){
    ALLELES_COUNTS<-DATA_GENOTYPES %>%
      pivot_longer(cols=-SNP,
                   names_to="Sample",
                   values_to="Genotype") %>%
      filter(!is.na(Genotype)) %>%
      mutate(N_Alleles=2L) %>%
      separate_longer_delim(Genotype,delim="/") %>%
      group_by(SNP) %>%
      mutate(N_Samples=n_distinct(Sample),
             N_Alleles=n(),
             N_DistinctAlleles=n_distinct(Genotype)) %>%
      group_by(SNP,Genotype,N_Samples,N_Alleles,N_DistinctAlleles) %>%
      summarise(N=n(),.groups="drop") %>%
      mutate(Frequency=N/N_Alleles) %>%
      dplyr::select(SNP,Allele=Genotype,Frequency,N_Samples,N_Alleles,N_DistinctAlleles) %>%
      pivot_wider(names_from=Allele,
                  values_from=Frequency,
                  values_fill=0)
  }else{
    ALLELES_COUNTS<-DATA_GENOTYPES %>%
      pivot_longer(cols=-SNP,
                   names_to="Sample",
                   values_to="Genotype") %>%
      filter(!is.na(Genotype)) %>%
      mutate(N_Alleles=2L) %>%
      separate_longer_delim(Genotype,delim="/") %>%
      group_by(SNP) %>%
      mutate(N_Samples=n_distinct(Sample),
             N_Alleles=n(),
             N_DistinctAlleles=n_distinct(Genotype)) %>%
      group_by(SNP,Genotype,N_Samples,N_Alleles,N_DistinctAlleles) %>%
      summarise(N=n(),.groups="drop") %>%
      mutate(Frequency=N) %>%
      dplyr::select(SNP,Allele=Genotype,Frequency,N_Samples,N_Alleles,N_DistinctAlleles) %>%
      pivot_wider(names_from=Allele,
                  values_from=Frequency,
                  values_fill=0)
  }
  
  return(ALLELES_COUNTS)
  
} 
