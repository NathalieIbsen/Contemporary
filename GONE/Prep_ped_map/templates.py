from gwf import AnonymousTarget
import os

#PART 4

#Preping plink files for Ne (GONe)(Part4).  

#Tempaltes: 

#Filter VCF pre calling plink files, remove mono- and multi allelic positions. 
def filter_vcf_pre_plink(VCF: str, out_path: str, species_year: str):
    """filter vcf pre calling plink files"""
    inputs={'Sorted_vcf': VCF}
    outputs={'biallelic_vcf': '{path}biallelic_maf_{name}.vcf'.format(path=out_path, name=species_year)
             }
    options={
    'cores': 1,
    'memory': '8g'
    }
    spec = """
    bcftools filter -e 'AC==0' {VCF} | bcftools view -q 0.04:minor -m2 -M2 -v snps -o {output}
    
    total_sites=$(bcftools view -H {VCF} | wc -l)
    biallelic_sites=$(bcftools view -H {output} | wc -l)

    echo "no. of sites in vcf: $total_sites" > {path}snp_count_{name}.txt
    echo "no. of biallelic sites post filter: $biallelic_sites" >> {path}snp_count_{name}.txt

    bcftools view -v snps {output} | bcftools query -f '%CHROM\n' | sort | uniq -c > {path}snps_pr_chr_{name}.txt

    """.format(VCF=VCF, output='{path}biallelic_maf_{name}.vcf'.format(path=out_path, name=species_year), name=species_year, path=out_path)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


#template for plinkfiles
def create_plink_files(VCF: str, out_path: str, species_year: str):
    """create_plink_ped_map_files"""
    inputs={'biallelic_vcf': VCF}
    outputs={'ped': '{path}maf_{name}.ped'.format(path=out_path, name=species_year),
             'map': '{path}maf_{name}.map'.format(path=out_path, name=species_year)
             }
    options={
    'cores': 1,
    'memory': '8g'
    }
    spec="""
    plink --vcf {VCF} --double-id --allow-extra-chr --recode --out {output} 
    """.format(VCF=VCF, output='{path}maf_{name}'.format(path=out_path, name=species_year))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


#In order for GONe to run, it needs a 1 in the first coll 
def Input_1_1C(ped: str, out_path: str, species_year: str):
    """input a 1 in the first coll"""
    inputs={'ped': ped}
    outputs={'ped_in_dir': '{path}snp_maf_{name}.ped'.format(path=out_path,name=species_year)}
    options={
    'cores': 1,
    'memory': '16g'
    }
    spec="""
    sed 's/^[^ ]*/1/' {ped} > {out_path}{new_name}
    """.format(ped=ped, out_path=out_path,\
                 new_name='snp_maf_{name}.ped'.format(name=species_year))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#Splitting the ped file into two population peds.  
def Split_ped(ped: str, out_path: str, species_year: str):
    """input a 1 in the first coll"""
    inputs={'ped': ped}
    outputs={'S_ped': '{out_path}S_snp_maf_{name}.ped'.format(name=species_year, out_path=out_path),
             'J_ped': '{out_path}J_snp_maf_{name}.ped'.format(name=species_year, out_path=out_path)}
    options={
    'cores': 1,
    'memory': '16g'
    }
    spec="""

    sed -n '1,10p' {ped} > {out_path}{J}
    sed -n '11,20p' {ped} > {out_path}{S}

    """.format(ped=ped, out_path=out_path,\
                 S='S_snp_maf_{name}.ped'.format(name=species_year),\
                    J='J_snp_maf_{name}.ped'.format(name=species_year))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


#Prep: Create a mapping file for next job
def Create_mapping_file(map: str, species_year: str, output_path: str):
    """Create a mapping_file: chr #num """
    inputs = {'map': map}
    output_filename = 'mapping{}.txt'.format(species_year)
    outputs = {'mapping_txt': output_path + output_filename}
    options = {'cores': 1, 'memory': '16g'}

    spec = """
    awk -F'\t' '{{print $1}}' {map} | sort -u | awk '{{print $0, ++count}}' > {txt}

    """.format(map=map, txt=output_path + output_filename)

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#Prep: Change chr names in map file to be "numeric" eg 1-n (n=no. of chr in genome)
def Prep_map_chr(map: str, mapping_txt: str, species_year: str, output_path: str):
    """input population as FID (first collum)"""
    inputs = {'map': map, 
              'mapping_txt': mapping_txt}
    output_filename = 'E1_maf_{}.map'.format(species_year)
    outputs = {'E1_map': output_path + output_filename}
    options = {'cores': 1, 'memory': '16g'}

    spec = """
    awk 'NR==FNR{{a[$1]=$2; next}} {{ $1=a[$1] }}1' {txt} {map} > {output}
    """.format(map=map, txt=mapping_txt, output=output_path + output_filename)

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#Input snp_names snp1-snpn in the map file
def Input_snp_in_map(map: str, out_path: str, species_year:str):
    """inputs snp_names in map file"""
    inputs={'map': map}
    outputs={'new_map': '{path}snp_maf_{name}.map'.format(path=out_path,name=species_year)}
    options={
    'cores': 1,
    'memory': '8g'
    }
    spec="""
    # Count variable to track the SNP number
    count=1

    # Process each line in the map file
    awk '{{ $2 = "snp" count++; print $1, $2, $3, $4 > "{output}" }}' {map}

    """.format(map=map, output='{path}snp_maf_{name}.map'.format(path=out_path,name=species_year))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#Input snp_names snp1-snpn in the map file
def double_and_devide_map(map: str, out_path: str, species_year:str):
    """inputs snp_names in map file"""
    inputs={'map': map}
    outputs={'pop_map': '{path}S_snp_maf_{name}.map'.format(path=out_path,name=species_year)}
    options={
    'cores': 1,
    'memory': '8g'
    }
    spec="""
    # Duplicate and rename the first file
    cp "{map}" "{path}J_snp_maf_{name}.map"

    # Duplicate and rename the second file
    cp "{map}" "{path}S_snp_maf_{name}.map"

    """.format(map=map, path=out_path, name=species_year)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)