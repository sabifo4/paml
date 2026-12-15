          seed = -1
       seqfile = data/aln_tipdat.phy
      treefile = data/tree_tipdat.tree
      mcmcfile = mcmc.txt
       outfile = out.txt

         ndata = 1               * 1 partition
       seqtype = 0               * 0: nucleotides; 1:codons; 2:AAs
       usedata = 1               * 0: no data; 1:seq like; 2:use in.BV; 3: out.BV
         clock = 1               * 1: global clock; 2: independent rates; 3: correlated rates
       TipDate = 1 100           * TipDate (1) & time unit
	   RootAge = 'B(0.07, 0.13)' * Root age | Must be specified when enabling tip-calibration dating
	  
         model = 4    * 0:JC69, 1:K80, 2:F81, 3:F84, 4:HKY85
         alpha = 0.5  * alpha for gamma rates at sites
         ncatG = 4    * No. categories in discrete gamma

     cleandata = 0    * remove sites with ambiguity data (1:yes, 0:no)?

       BDparas = 2 1 0 1.8 C * birth, death, sampling
   alpha_gamma = 2 4 * prior for alpha in the gamma model
   kappa_gamma = 2 2 * prior for kappa in the HKY model

   rgene_gamma = 2 1.4  * gamma prior for overall rates for genes
  sigma2_gamma = 2 20   * gamma prior for sigma^2 (for clock=2 or 3)

         print = 2
	    burnin = 10
      sampfreq = 10 
       nsample = 100
