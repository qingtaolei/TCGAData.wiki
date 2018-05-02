# Process the birdseed format data of SNP Array 6.0 downloaded from TCGA Breast Cancer Project
Working directory: /sgi/TCGAArray6SNP

## Covert TCGA Birdseed to VCF
Using BirdseedToVcf to convert birdseed file to VCF file. BirdseedToVcf was developed by Broad Institute. http://archive.broadinstitute.org/cancer/cga/contest_prepare2

python BirdseedToVCF.py \
--birdseed birdseed.calls.txt \
--output_vcf GBM-Native-02-0047-Normal.vcf \
--snp_annotation_file GenomeWideSNP_6.na30.annot.hg18.csv.pickle \
--array_sample TRIBE_p_TCGAaffx_B1_2_GBM_Nsp_GenomeWideSNP_6_D08_155834 \
--vcf_sample GBM-Native-02-0047-Normal \
--fasta ~/fasta/hg18.fasta \
--add_chr


ls -R |awk '/.birdseed.data.txt$/{print i$0}' i=`pwd`'/'  | grep birdseed

April 4, 2018
Convert birdseed to Vcf
Using BirdseedToVcf to convert birdseed to vcd. There are some errors in processing the birdseed file, so I just modified the source file of BirdseedToVcf to mute the error (line 270, 278, 279). 
conBird2Vcf.sh:
python /home/tao/taoqing/softwares/birdseed2vcf/BirdseedToVCF.py --birdseed $1.birdseed.data.txt --output_vcf $1.vcf --snp_annotation_file /home/tao/taoqing/softwares/birdseed2vcf/GenomeWideSNP_6.na30.annot.hg19.csv.pickle --array_sample $1 --vcf_sample $2 --fasta /home/tao/taoqing/softwares/birdseed2vcf/hg19.fasta --add_chr

Shell script to execute the conBird2Vcf.sh:
nan=birdseed file name
nam=${line%%.birdseed.data.txt} 
sh /home/tao/taoqing/softwares/birdseed2vcf/conBird2Vcf.sh $nam ${nam}.SNP6


## Merge all normal and tumor TCGA VCF files

April 5, 2018

***
Using vcftools to merge all the 2263 vcf files together.

nam=${line%%.birdseed.data.txt} 
vcf-sort ${nam}.vcf > ${nam}.sort.vcf
bgzip ${nam}.sort.vcf
tabix -p vcf ${nam}.sort.vcf.gz


## Basic Statistic of VCF file
vcftools --vcf merge_tcga_brca_2663_snp.vcf

convert to plink
vcftools --vcf merge_tcga_brca_2663_snp.vcf --plink --chr chr21 --out merge_tcga_brca_2663_snp_plink_chr21

## Forensic Sample Origin Analysis
vcftools  --gzvcf  merge_tcga_brca_2663_snp.vcf.gz --snps forensicLocus.txt --plink-tped --out merge_tcga_brca_132forensicLocus

Using GeneralTest.R to check the consistency of these forensic SNPs in tumor and normal samples.


## Process Normal Sample 
Extract only normal sample

Vcftoos --gzvcf  merge_tcga_brca_2663_snp.vcf.gz --keep normalsamplename.txt  --recode --recode-INFO-all --out merge_tcga_brca_2663_snp_normal 


## Basic statistic for normal samples

plink1.9 --gzvcf  merge_tcga_brca_2663_snp_normal.recode.vcf.gz --freqx --missing --hardy --mendel --het  --ibc --check-sex --impute-sex --out normal_sample_summary 

plink1.9 --vcf  merge_tcga_brca_2663_snp_normal.recode.vcf.gz --freqx --freq --missing --hardy --mendel --het  gz --ibc --check-sex --out normal_sample_summary --double-id

## Population Clustering Analysis

### Data filtering criteria
Should consider several criteria
1). Should only use autosome SNP
2). maf>5%
3). HEW p< 0.01/1000
4). Missing rate < 10%

vcftools  --gzvcf  merge_tcga_brca_2663_snp_normal.recode.vcf.gz --maf 0.05 --not-chr  chrY --not-chr  chrX --exclude   HEW_failed_snps.txt  —snp hapmap_rs.txt --plink  --out merge_tcga_brca_2663_snp_normal_maf0.05_HEW_autosome
vcftools  --gzvcf  merge_tcga_brca_2663_snp_normal.recode.vcf.gz --maf 0.05 --not-chr  chrY --not-chr  chrX --exclude   HEW_failed_snps.txt --snps hapmap_rs.txt --plink  --out merge_tcga_brca_2663_snp_normal_maf0.05_HEW_autosome_hapmapSNP

## Merge HapMap3 and TCGA
Try to merge two file first, it will give an error report, and generate an .missnp file, then using --exclude to remove those SNPs.
plink1.9  --bfile /home/tao/taoqing/references/hapmap3/hapmap3_r1_b37_fwd_consensus.qc.poly.recode --merge merge_tcga_brca_2663_snp_normal_maf0.05_HEW_autosome --make-bed --out merge_hapmap3

Follow HapMapTCGAMerge.txt to extract the shared SNPs between HapMap and TCGA, then merge them with plink merge model1 (defult model)
plink1.9 --bfile hapmap3_r1_b37_fwd_consensus.qc.poly.recode.rmunmatch  --extract tcga_hapmap_overlaped_snps.txt --make-bed --out hapmap3_r1_b37_fwd_consensus.qc.poly.recode.rmunmatch_tcgashared_snps

plink1.9 --bfile merge_tcga_brca_2663_snp_normal_maf0.05_HEW_autosome.rmunmatch  --extract tcga_hapmap_overlaped_snps.txt --make-bed --out merge_tcga_brca_2663_snp_normal_maf0.05_HEW_autosome.rmunmatch_hapmapshared_snps

plink1.9 --bfile hapmap3_r1_b37_fwd_consensus.qc.poly.recode.rmunmatch_tcgashared_snps --bmerge merge_tcga_brca_2663_snp_normal_maf0.05_HEW_autosome.rmunmatch_hapmapshared_snps  --make-bed --out merge_hapmap3_TCGA_model1


### PCA
plink1.9  --bfile merge_hapmap3_TCGA_model1 --pca --out merge_hapmap3_TCGA_model1


### HCA
plink1.9  --bfile merge_hapmap3_TCGA_model1 --cluster --out merge_hapmap3_TCGA_model1



# Process the tangent format CNV data of SNP 6.0 downloaded from TCGA Breast Cancer Project

## Data Annotation

/home/tao/taoqing/softwares/birdseed2vcf/AnnotateTangent.sh 240f477c-37f1-4d07-982a-51c3398006ee/GOOFS_p_TCGA_b117_118_SNP_N_GenomeWideSNP_6_E06_778014.tangent.copynumber.data.txt  GOOFS_p_TCGA_b117_118_SNP_N_GenomeWideSNP_6_E06_778014

## Segmentation with Bioconductor DNACopy package 

DNACopy.R
https://github.com/qingtaolei/TCGAData



Select samples for the following analysis

Selection criteria 2018-05-02


