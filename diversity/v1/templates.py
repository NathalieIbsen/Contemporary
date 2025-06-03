from gwf import AnonymousTarget
import os

#Template for estimating diversity parameters


#estimating heterozygosity
def Ref_softlink(reference_genome: str, softlink_path:str, softlink_name:str):
    """Creating softlinks"""
    inputs={'reference_genome': reference_genome}
    outputs={'softlink': softlink_path + '/' + softlink_name,
             'index': softlink_path + '/' + softlink_name + '.fai'}
    options={
    'cores': 1,
    'memory': '8g'
    }
    spec="""
    cd {path} 
    ln -s {reference_genome} {name}

    samtools faidx {name}
    """.format(reference_genome=reference_genome, path=softlink_path, name=softlink_name)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


#Create intergenic bed

#Create_bed 

def intergenic_bed(GFF: str, species: str, step_path: str, reference_genome: str):
    """Create a bed file over intergenic regions"""
    inputs = {'ref': reference_genome, 'GFF': GFF}
    outputs = {'intergenic_bed': '{path}{spp}_intergenic_regions.bed'.format(path=step_path, spp=species), 
               'genes_bed': '{path}{spp}_genes.bed'.format(path=step_path, spp=species),
               'CDS_bed': '{path}{spp}_CDS.bed'.format(path=step_path, spp=species)}
    options = {'cores': 1, 'memory': '8g'}
    spec = """
    # create a chromosome size file for bedtools
    cut -f1,2 {ref}.fai > {path}{spp}_chr_size.txt

    # Sort the GFF file by chromosome and coordinates
    cat {input_gff} | awk '$1 ~ /^#/ {{print $0;next}} {{print $0 | "sort -k1,1 -k4,4n -k5,5n"}}' > {path}{spp}_sorted.gff

    #Just incase "someone" put in  the full genomes as a reference sequence ! 
    grep -v "RefSeq" {path}{spp}_sorted.gff > {path}{spp}_sorted_noref.gff

    #sort the chromosome.txt (size file)
    sort -k1,1 -k2,2n {path}{spp}_chr_size.txt > {path}{spp}_sorted_chr_size.bed 

    #FOR AGUR## the two first lines should be removed! (contigs)                                     !!!!!!
    #tail -n +3 "{path}{spp}_sorted_chr_size.bed" > "{path}{spp}_sorted_chr_size.bed.tmp" && mv "{path}{spp}_sorted_chr_size.bed.tmp" "{path}{spp}_sorted_chr_size.bed"
    #sed -i 's/[\t]*$//' {path}{spp}_sorted_chr_size.bed
    
    #Extract gene regions from annotation
    awk '$3 == "gene" {{print $1 "\t" $4 "\t" $5}}' {path}{spp}_sorted_noref.gff > {path}{spp}_genes.bed

    ##FOR ThLi## the chr names are off(|ENA|NAME|NAME.1) _ therefore use below when Running for this species. !!!! 
    #sed -i 's/^ENA_[^_]*_//' {path}{spp}_genes.bed

    # Extract regions not in genes
    bedtools complement -i {path}{spp}_genes.bed -g {path}{spp}_sorted_chr_size.bed > {path}{spp}_intergenic_regions.bed

    #Extract CDS regions from annotation
    awk '$3 == "CDS" {{print $1 "\t" $4 "\t" $5}}' {path}{spp}_sorted_noref.gff > {path}{spp}_CDS.bed

    ##FOR ThLi, the chr names are off, therefore use below when Running for this species. !!!! 
    #sed -i 's/^ENA_[^_]*_//' {path}{spp}_CDS.bed

    """.format(input_gff=GFF, ref=reference_genome, path=step_path, spp=species)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


#estimating heterozygosity
def het_estimator(file: str, species_pop_year: str, out_path: str, identifier:str):
    """estimating heterozygosity"""
    inputs={'Filtered_population_vcf': file}
    outputs={'het': '{path}/{type}_{name}.het'.format(path=out_path, type=identifier, name=species_pop_year)}
    options={
    'cores': 1,
    'memory': '8g'
    }
    spec="""
    vcftools --vcf {VCF} --out {output} --het 
    """.format(VCF=file, output='{path}/{type}_{name}'.format(path=out_path, type=identifier, name=species_pop_year))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#estimating heterozygosity
def het_regions(file: str, species_pop_year: str, out_path: str, bed:str, identifier:str):
    """estimating heterozygosity, in regiongs (.bed)"""
    inputs={'Filtered_population_vcf': file}
    outputs={'het': '{path}/{type}_{name}.het'.format(path=out_path, type=identifier, name=species_pop_year)}
    options={
    'cores': 1,
    'memory': '8g'
    }
    spec="""
    vcftools --vcf {VCF} --bed {bed} --out {output} --het 
    """.format(VCF=file, bed=bed, output='{path}/{type}_{name}'.format(path=out_path, type=identifier, name=species_pop_year))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


#estimating pi pr. site
def pi_window_estimator(file: str, species_pop_year: str, out_path: str, bed:str, identifier: str):
    """estimating PI In windows"""
    inputs={'Filtered_population_vcf': file, 
            'bed': bed}
    outputs={'window': '{path}{type}{name}.sites.pi'.format(path=out_path, name=species_pop_year, type=identifier)}
    options={
    'cores': 1,
    'memory': '8g'
    }
    spec="""
    vcftools --vcf {VCF} --bed {bed} --out {output} --site-pi
    """.format(VCF=file, bed=bed, output='{path}{type}{name}'.format(path=out_path, name=species_pop_year, type=identifier))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#estimating relatedness
def relatedness_estimator(file: str, species_pop_year: str, out_path: str):
    """estimating relatedness"""
    inputs={'Filtered_Norepeats_population_vcf': file}
    outputs={
            'relatedness': '{path}/{name}.relatedness'.format(path=out_path, name=species_pop_year)}
    options={
    'cores': 1,
    'memory': '8g'
    }
    spec="""
    vcftools --vcf {VCF} --out {output} --relatedness
    """.format(VCF=file, output='{path}/{name}'.format(path=out_path, name=species_pop_year))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#estimating allelefreg
def freq_estimator(file: str, species_pop_year: str, out_path: str):
    """Removing SNPs 5bp within indel, indels, min & max read depth, min genotype quality"""
    inputs={'Filtered_Norepeats_population_vcf': file}
    outputs={'freq': '{path}/{name}.frq'.format(path=out_path, name=species_pop_year)}
    options={
    'cores': 1,
    'memory': '8g'
    }
    spec="""
    vcftools --vcf {VCF} --out {output} --freq 
    """.format(VCF=file, output='{path}/{name}'.format(path=out_path, name=species_pop_year))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#estimating deviation from hardy 
def hwe_estimator(file: str, species_pop_year: str, out_path: str):
    """Removing SNPs 5bp within indel, indels, min & max read depth, min genotype quality"""
    inputs={'Filtered_Norepeats_population_vcf': file}
    outputs={'hwe': '{path}/{name}.hwe'.format(path=out_path, name=species_pop_year)}
    options={
    'cores': 1,
    'memory': '8g'
    }
    spec="""
    vcftools --vcf {VCF} --out {output} --hardy 
    """.format(VCF=file, output='{path}/{name}'.format(path=out_path, name=species_pop_year))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)