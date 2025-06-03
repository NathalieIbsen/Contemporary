from gwf import AnonymousTarget
import os

#Templates for filtering


#Sort genome vcf -> sorted.vcf
def Sort_vcf(vcf: str, species_name_year: str, path: str, samples: list):
    """Sort vcf"""
    output_file = '{path}sorted_{name}.vcf'.format(path=path, name=species_name_year)
    inputs={'genome_vcf': vcf}
    outputs={'sorted_genome_vcf': output_file}
    options={
    'cores': 1,
    'memory': '8g',
    'walltime': '24:00:00'
    }
    spec="""
    bcftools view -s {samples} {vcf} | bcftools sort > {output}
    """.format(vcf=vcf, output=output_file, samples=','.join(samples))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


#F1 - Filtering SNPs 5bp_indel, and exclude non-autosomal chr
def filter_snps_5bp_indels(file: str, species_name_year: str, path: str, keep_chr: str):
    """Removing SNPs 5bp within indel, indels, min & max read depth, min genotype quality"""
    inputs={'genome_vcf': file}
    outputs={'F1_genome_vcf': '{path}F1_{name}.vcf'.format(path=path, name=species_name_year)}
    options={
    'cores': 1,
    'memory': '8g',
    'walltime': '24:00:00'
    }
    spec="""
    bcftools view -t {keep_chr} -Ou {VCF} | \
    bcftools filter --SnpGap 5:indel \
    > {path}F1_{name}.vcf
    #ONLY THLI
    #bcftools view -s ^ThLi_04_J_2022 {path}F1_{name}.vcf > {path}F1_{name}.vcf
    """.format(VCF=file, path=path, name=species_name_year, keep_chr=keep_chr)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#F2 -Filtering allelic balence -> F2_genome.vcf 
def filter_AB(file: str, species_name_year: str, path: str):
    """Removing SNPs based on allelic blance -> Filtered_genome.vcf """
    inputs={'F1_genome_vcf': file}
    outputs={'F2_genome_vcf': '{path}F2_{name}.vcf'.format(path=path, name=species_name_year)}
    options={
    'cores': 1,
    'memory': '8g',
    'walltime': '16:00:00'
    }
    spec="""
    if [ "$USER" == "naib" ]; then 
        echo "User is naib"
        source /home/"$USER"/.bashrc
        source activate vcflib
        echo "vcflib is active"
        else
        echo "User is not naib - Check your envs"
    fi

    vcffilter -s -f "AB > 0.25 & AB < 0.75 | AB < 0.01" {VCF} \
    > {output}
    """.format(VCF=file, output='{path}F2_{name}.vcf'.format(path=path, name=species_name_year))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#F3 - Filtering SNPs, indels, min/max dp, minGQ
def filter_indels_min_max_dp_minGQ(file: str, species_name_year: str, path: str):
    """Removing: indels, min & max read depth, min genotype quality"""
    inputs={'F2_genome_vcf': file}
    outputs={'F3_genome_vcf': '{path}F3_{name}.recode.vcf'.format(path=path, name=species_name_year)}
    options={
    'cores': 1,
    'memory': '8g',
    'walltime': '12:00:00'
    }
    spec="""
    if [ "$USER" == "naib" ]; then 
        echo "User is naib"
        source /home/"$USER"/.bashrc
        source activate vcf
        echo "vcf active"
        else
        echo "User is not naib - Check your envs"
    fi
    
    vcftools --vcf {VCF} --minDP 8 --maxDP 80 --minGQ 20 --remove-indels \
    --out {output} --recode --recode-INFO-all
    """.format(VCF=file, output='{path}F3_{name}'.format(path=path, name=species_name_year))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


#F4 no missing data -> Filtered_genome.vcf (Containing repeats) OOOBS!!!!! 
def filter_no_missing_data(file: str, species_name_year: str, path: str, output_path: str):
    """Removing SNPs with missing data -> Filtered_genome.vcf (Containing repeats)"""
    inputs={'F3_genome_vcf': file}
    outputs={'filtered_genome_vcf': '{path}filtered_{name}.recode.vcf'.format(path=output_path, name=species_name_year)}
    options={
    'cores': 1,
    'memory': '8g',
    'walltime': '48:00:00'
    }
    spec=""" 
    vcftools --vcf {VCF} \
    --max-missing 1 \
    --out {output} --recode --recode-INFO-all
    """.format(VCF=file, output='{path}filtered_{name}'.format(path=output_path, name=species_name_year))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#Create repeats_bed_file for F5 filtering 
def repeats_bed(file: str, species_name_year: str, path: str):
    """Extract repetitative regions from repeats.gff -> repeats.bed"""
    inputs={'repeats.gff': file}
    outputs={'repeats.bed': '{path}repeats_{name}.bed'.format(path=path, name=species_name_year)}
    options={
    'cores': 1,
    'memory': '8g'
    }
    spec = """
    awk '{{print $1 "\t" $4 "\t" $5}}' \\
    {GFF} \\
    > {output}
    """.format(GFF=file, output=f'{path}repeats_{species_name_year}.bed')
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#F5 - Filtering out repeats -> Norepeats_filtered_genome.vcf
def filter_repeats(file: str, bed: str, species_name_year: str, path: str):
    """Removing repetitative regions"""
    inputs={'filtered_genome_vcf': file, }
    outputs={'Norepeats_filtered_genome': '{path}Norepeats_filtered_{name}.vcf'.format(path=path, name=species_name_year)}
    options={
    'cores': 1,
    'memory': '8g',
    'walltime': '12:00:00' 
    }
    spec="""
    bcftools view -T ^{BED} {VCF} \
    > {output}
    """.format(VCF=file, output='{path}Norepeats_filtered_{name}.vcf'.format(path=path, name=species_name_year), BED=bed)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#-------- Postfilering. 

# Count and outout filtering states 
def filtering_stats(genome_vcf: str, F1_genome_vcf: str, F2_genome_vcf: str, F3_genome_vcf: str, \
                     filtered_genome_vcf: str, Norepeats_filtered_genome: str, \
                     species_name_year: str, path: str):
    """Count no of positions """
    output_file = '{path}{name}_Filtering_counts.txt'.format(path=path, name=species_name_year)
    inputs={'genome_vcf': genome_vcf, \
            'F1_genome_vcf': F1_genome_vcf, \
            'F2_genome_vcf': F2_genome_vcf, \
            'F3_genome_vcf': F3_genome_vcf, \
            'filtered_genome_vcf': filtered_genome_vcf, \
            'Norepeats_filtered_genome_vcf': Norepeats_filtered_genome }
    outputs={'counts': output_file}
    options={
    'cores': 2,
    'memory': '16g',
    'walltime': '12:00:00'
    }
    spec="""
    for file in {VCF1} {VCF2} {VCF3} {VCF4} {VCF5} {VCF6}
    do
        # Run the command  and append the output to a new file.txt
        grep -v "^#" "$file" | wc -l >> {output}
    done 
    """.format(VCF1=genome_vcf, VCF2=F1_genome_vcf, VCF3=F3_genome_vcf, VCF4=F2_genome_vcf, VCF5=filtered_genome_vcf, VCF6=Norepeats_filtered_genome, output=output_file)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


# Split genome vcf -> population files 
def spilt_genome_vcf(file: str, out_prefix: str, sample_lists: list):
    """split genome vcf -> population files"""
    output_file = '{path}/{name}.vcf'.format(path=os.path.dirname(file), name=out_prefix)
    inputs={'genome_vcf': file}
    outputs={'population_vcf': output_file}
    options={
    'cores': 2,
    'memory': '8g'
    }
    spec="""
    bcftools view -s {sample} --force-samples \
        -o {output} \
        {VCF} 
    """.format(VCF=file, output=output_file, sample=','.join(sample_lists))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)