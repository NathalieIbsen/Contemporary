from gwf import AnonymousTarget
import os


#Template for pca and admixture analysis.  

#Templates for pca 
#Pre_Pca_&_admix CALL singletons on the filtered population file, containing no repeats!  
def call_singletons(VCF: str, out_path: str, species_year: str):
    """calling singletons appearing cross both populations - Non informative"""
    inputs={'Filtered_population_vcf': VCF}
    outputs={'singletons': '{path}{name}.singletons'.format(path=out_path, name=species_year)}
    options={
    'cores': 1,
    'memory': '8g',
    'walltime': '10:00:00'
    }
    spec="""
    vcftools --vcf {VCF} --out {output} --singletons
    """.format(VCF=VCF, output='{path}{name}'.format(path=out_path, name=species_year))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#Pre_Pca_&_admix REMOVE singletons on the filtered population file, containing no repeats!  
def remove_singletons(VCF: str, singletons:str, out_path: str, species_year: str):
    """Removing singletons appearing cross both populations - Non informative"""
    inputs={'Filtered_population_vcf': VCF,
            'singletons': singletons,
             }
    outputs={'population_vcf_noSingletons': '{path}{name}_noRepeats_noSingletons.recode.vcf'.format(path=out_path, name=species_year)}
    options={
    'cores': 1,
    'memory': '8g',
    'walltime': '24:00:00'
    }
    spec="""
    vcftools --vcf {VCF} --max-missing 1.0 --exclude-positions {singletons} --out {outprefix} --recode
    """.format(VCF=VCF, singletons=singletons, outprefix='{path}{name}_noRepeats_noSingletons'.format(path=out_path, name=species_year))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#Pre_Pca_&_admix LD prunning!  
def LD_prun(VCF: str, out_path: str, species_year: str, LD_threshold: str):
    """LD Prunning on the population vcf"""
    inputs={'population_vcf_noSingletons': VCF}
    outputs={'prune.out': '{path}{name}_{LD}.prune.out'.format(path=out_path, name=species_year, LD=LD_threshold), 
             'prune.in': '{path}{name}_{LD}.prune.in'.format(path=out_path, name=species_year, LD=LD_threshold),
             'nosex': '{path}{name}_{LD}.nosex'.format(path=out_path, name=species_year, LD=LD_threshold),
             'log': '{path}{name}_{LD}.log'.format(path=out_path, name=species_year, LD=LD_threshold),
             }
    options={
    'cores': 1,
    'memory': '8g',
    'walltime': '10:00:00'
    }
    spec="""
    plink --vcf {VCF} --double-id --allow-extra-chr \
    --set-missing-var-ids @:#\$1,\$2 \
    --indep-pairwise 50 10 {LD_threshold} --out {outprefix}
    """.format(VCF=VCF, LD_threshold=LD_threshold, outprefix='{path}{name}_{LD}'.format(path=out_path, name=species_year, LD=LD_threshold))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#RUN THE PCA analysis ON the prunned snps, AND write input files for Admixture ! 
def PCA_prunned_snps(VCF: str, out_path: str, species_year: str, prune_in:str, LD_threshold: str):
    """PCA on prunned snps + creating plink files"""
    inputs={'population_vcf_noSingletons': VCF, 
            'prunein': prune_in}
    outputs={'bim': '{path}{name}_{LD}results.bim'.format(path=out_path, name=species_year, LD=LD_threshold), 
             'bed': '{path}{name}_{LD}results.bed'.format(path=out_path, name=species_year, LD=LD_threshold),
             'fam': '{path}{name}_{LD}results.fam'.format(path=out_path, name=species_year, LD=LD_threshold),
             'eigenval': '{path}{name}_{LD}results.eigenval'.format(path=out_path, name=species_year, LD=LD_threshold),
             'eigenvec': '{path}{name}_{LD}results.eigenvec'.format(path=out_path, name=species_year, LD=LD_threshold),
             'no.sex': '{path}{name}_{LD}results.nosex'.format(path=out_path, name=species_year, LD=LD_threshold),
             'log': '{path}{name}_{LD}results.log'.format(path=out_path, name=species_year, LD=LD_threshold),
             }
    options={
    'cores': 4,
    'memory': '120g',
    'walltime': '10:00:00'
    }
    spec="""
    plink --vcf {VCF} --double-id --allow-extra-chr --geno 0.05 \
    --set-missing-var-ids @:#\$1,\$2 \
    --extract {prunein} \
    --make-bed --pca --out {outprefix}
    """.format(VCF=VCF, prunein=prune_in, outprefix='{path}{name}_{LD}results'.format(path=out_path, LD=LD_threshold, name=species_year))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#Templates for admixture
#Exchange the first column by 0, rename and move bed file to fit bim
def prep_admix_input(bim: str, bed: str, path: str, species_year: str, fam: str, LD_threshold: str):
    """Exchange the first column by 0, rename and move bed file to fit bim"""
    inputs={'bim': bim,
            'bed': bed,
            'fam': fam}
    outputs={'out_bim': '{path}{name}_{LD}admix.bim'.format(path=path, name=species_year, LD=LD_threshold), 
             'out_bed': '{path}{name}_{LD}admix.bed'.format(path=path, name=species_year, LD=LD_threshold),
             'out_fam': '{path}{name}_{LD}admix.fam'.format(path=path, name=species_year, LD=LD_threshold)
             }
    options={
    'cores': 1,
    'memory': '8g',
    'walltime': '10:00:00'
    }
    spec="""
    awk '{{$1="0";print $0}}' {bim} > {out_bim}
    cp {fam} {out_fam}
    cp {bed} {out_bed}
    """.format(bim=bim, out_bim='{path}{name}_{LD}admix.bim'.format(path=path, name=species_year, LD=LD_threshold),\
                bed=bed, out_bed='{path}{name}_{LD}admix.bed'.format(path=path, name=species_year, LD=LD_threshold),\
                fam=fam, out_fam='{path}{name}_{LD}admix.fam'.format(path=path, name=species_year, LD=LD_threshold))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#Running admixture in a bed, bim & fam files, with the defined upper and lower population numbers
def run_ADMIXTURE_in_loop(bed: str, path: str, species_year: str, upper: int, lower: int,  LD_threshold: str):
    """Running admixture in a bed, bim & fam files, with the defined upper and lower population numbers"""
    inputs={'bed': bed}
    outputs={'Q': '{path}{name}_{LD}admix.5.Q'.format(path=path, name=species_year, LD=LD_threshold),
             'P': '{path}{name}_{LD}admix.5.P'.format(path=path, name=species_year, LD=LD_threshold),
             'out': '{path}{name}{LD}.out_5'.format(path=path, name=species_year, LD=LD_threshold),
             }
    options={
    'cores': 1,
    'memory': '8g',
    'walltime': '10:00:00'
    }
    spec=f"""
    cd {path}
    for i in $(seq {lower} {upper})
    do
        admixture --cv {bed} $i 
    done
    
    for i in $(seq {lower} {upper}) 
   do
        admixture --cv {bed} $i > {outputs['out']}_$i
    done
    """
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#Extract CV errors from the out files 
def Extract_cv_ADMIXTURE(path: str, species_year: str, out: str, LD_threshold: str):
    """Extract CV errors from the out files """
    inputs={'out_files': out}
    outputs={'cv': '{path}{name}_{LD}admix.cv.error'.format(path=path, name=species_year, LD=LD_threshold)}
    options={
    'cores': 1,
    'memory': '8g',
    'walltime': '10:00:00'
    }
    spec="""
    grep "CV" {path}*out_* | awk '{{print $3,$4}}' | cut -c 4,7-20 > {CV}

    """.format(path=path, CV='{path}{name}_{LD}admix.cv.error'.format(path=path, name=species_year, LD=LD_threshold))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


#Obs Admix dont get the .out -> there for it is run in two loops, the last only calculating Cross validation error. 
#    for i in $(seq {lower} {upper}) 
#    do
#        admixture --cv {bed} $i > {outputs['out']}_$i
#    done