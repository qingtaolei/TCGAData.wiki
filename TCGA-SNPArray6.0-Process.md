# Process the birdseed format data of SNP 6.0 which have beed downloaded from TCGA Breast Cancer Project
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



## Merge TCGA vcf files

April 5, 2018
Using vcftools to merge all the 2263 vcf files together.

nam=${line%%.birdseed.data.txt} 
vcf-sort ${nam}.vcf > ${nam}.sort.vcf
bgzip ${nam}.sort.vcf
tabix -p vcf ${nam}.sort.vcf.gz


## Basic Statistic of VCF file
vcftools --vcf merge_tcga_brca_2663_snp.vcf

convert to plink
vcftools --vcf merge_tcga_brca_2663_snp.vcf --plink --chr chr21 --out merge_tcga_brca_2663_snp_plink_chr21

Integrate HapMap Data
plink1.9 --bfile hapmap_r23a --make-bed --out hapmap_r23a_QT
Covert to ped
plink1.9 --bfile  hapmap_r23a_QT --chr chr21 --recode tab  --out  hapmap_r23a_QT_chr21


## Merge hapmap and TCGA 21
plink1.9 --merge-list merge_hapmap_tcga_chr21.txt --merge-equal-pos --merge-mode 3 --recode tab --out hapmap_tcga_chr21_model3


hapmap_r23a_QT_chr21.ped hapmap_r23a_QT_chr21.map
merge_tcga_brca_2663_snp_plink_chr21.ped merge_tcga_brca_2663_snp_plink_chr21.map

## Population Clustering Analysis

PCA
plink1.9  --file hapmap_tcga_chr21 --pca --out hapmap_tcga_chr21_pca

plink1.9  --file  merge_tcga_brca_2663_snp.vcf.gz --pca --out merge_tcga_brca_2663_snp

plink1.9  --file merge_tcga_brca_2663_snp_normal_maf0.05_HEW_autosome --pca --out merge_tcga_brca_2663_snp_normal_maf0.05_HEW_autosome

HCA
plink1.9  --vcf  merge_tcga_brca_2663_snp.vcf.gz --cluster --out merge_tcga_brca_2663_snp_cluster —double-id

Should consider several criteria
1). Should only use autosome SNP
2). maf>5%
3). HEW p< 0.01/1000
4). Missing rate < 10%

vcftools  --gzvcf  merge_tcga_brca_2663_snp_normal.recode.vcf.gz --maf 0.05 --not-chr  chrY --not-chr  chrX --exclude   HEW_failed_snps.txt  —snp hapmap_rs.txt --plink  --out merge_tcga_brca_2663_snp_normal_maf0.05_HEW_autosome


## hapmap SNPs for PCA
vcftools  --gzvcf  merge_tcga_brca_2663_snp_normal.recode.vcf.gz --maf 0.05 --not-chr  chrY --not-chr  chrX --exclude   HEW_failed_snps.txt --snps hapmap_rs.txt --plink  --out merge_tcga_brca_2663_snp_normal_maf0.05_HEW_autosome_hapmapSNP

plink1.9  --file merge_tcga_brca_2663_snp_normal_maf0.05_HEW_autosome_hapmapSNP --pca --out merge_tcga_brca_2663_snp_normal_maf0.05_HEW_autosome_hapmapSNP

#2018, April 25
plink1.9  --bfile /home/tao/taoqing/references/hapmap3/hapmap3_r1_b37_fwd_consensus.qc.poly.recode --pca --out Only_hapmap3_hg19

#2018, April 26
plink1.9  --bfile /home/tao/taoqing/references/hapmap3/hapmap3_r1_b37_fwd_consensus.qc.poly.recode --merge merge_tcga_brca_2663_snp_normal_maf0.05_HEW_autosome --make-bed --out merge_hapmap3

plink1.9 --bfile hapmap3_r1_b37_fwd_consensus.qc.poly.recode.rmunmatch --bmerge merge_tcga_brca_2663_snp_normal_maf0.05_HEW_autosome.rmunmatch --merge-mode 3 --make-bed --out merge_hapmap3_TCGA_model3 &


plink --bfile source2 --flip merged.missnp --make-bed --out source2_trial


## Forensic Sample Origin Analysis
vcftools  --gzvcf  merge_tcga_brca_2663_snp.vcf.gz --snps forensicLocus.txt --plink-tped --out merge_tcga_brca_132forensicLocus


vcftools  --vcf  merge_tcga_brca_2663_snp.vcf.gz --snps forensicLocus.txt --plink-tped --out merge_tcga_brca_132forensicLocus


## Process Normal Sample 
Pick out normal sample
plink1.9  --file  merge_tcga_brca_2663_snp.vcf.gz --keep normalsamplename.txt --recode tab --out merge_tcga_brca_2663_snp_normal


Vcftoos --gzvcf  merge_tcga_brca_2663_snp.vcf.gz --keep normalsamplename.txt  --recode --recode-INFO-all --out merge_tcga_brca_2663_snp_normal 


vcftools  --vcf   merge_tcga_brca_2663_snp_normal.recode.vcf.bak --plink --out merge_tcga_brca_normal


plink1.9  --file  merge_tcga_brca_normal --pca --out merge_tcga_brca_2663_snp_normal_clust

## Basic statistic for normal samples

plink1.9 --gzvcf  merge_tcga_brca_2663_snp_normal.recode.vcf.gz --freqx --missing --hardy --mendel --het  --ibc --check-sex --impute-sex --out normal_sample_summary 

plink1.9 --vcf  merge_tcga_brca_2663_snp_normal.recode.vcf.gz --freqx --freq --missing --hardy --mendel --het  gz --ibc --check-sex --out normal_sample_summary --double-id
plink1.9 --bfile hapmap_r23a_QT --merge merge_tcga_brca_normal --merge-mode 5 --out merge_tcga_hapmap

plink1.9 --file merge_tcga_hapmap --freq  --out hapmap_summary



Process the tangent format CNV data of SNP 6.0 which have beed downloaded from TCGA Breast Cancer Project

## Data Annotation

/home/tao/taoqing/softwares/birdseed2vcf/AnnotateTangent.sh 240f477c-37f1-4d07-982a-51c3398006ee/GOOFS_p_TCGA_b117_118_SNP_N_GenomeWideSNP_6_E06_778014.tangent.copynumber.data.txt  GOOFS_p_TCGA_b117_118_SNP_N_GenomeWideSNP_6_E06_778014

## Segmentation with Bioconductor DNACopy package 

DNACopy.R
https://github.com/qingtaolei/TCGAData



Select samples for the following analysis

Selection criteria 2018-05-02


