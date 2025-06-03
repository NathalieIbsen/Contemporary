from gwf import AnonymousTarget
import os

#PART 3

#Preping plink files for RUNS (Detect RUNS)(Part3).  

#Tempaltes: 



#template for plinkfiles
def create_plink_files(VCF: str, out_path: str, species_year: str):
    """create_plink_ped_map_files"""
    inputs={'Sorted_vcf': VCF}
    outputs={'ped': '{path}{name}.ped'.format(path=out_path, name=species_year),
             'map': '{path}{name}.map'.format(path=out_path, name=species_year)
             }
    options={
    'cores': 1,
    'memory': '8g'
    }
    spec="""
    plink --vcf {VCF} --double-id --allow-extra-chr --recode --out {output} 
    """.format(VCF=VCF, output='{path}{name}'.format(path=out_path, name=species_year))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#Prep: Order the .ped file based their individuel ID no. (-k1.6,1.7) 
def Prep_ped(ped: str, input_path: str, species_year: str):
    """Orderer ped. files based on sample list"""
    inputs={'ped': ped}
    outputs={'ordered_ped': '{path}Ordered_{name}.ped'.format(path=input_path, name=species_year)}
    options={
    'cores': 1,
    'memory': '8g'
    }
    spec="""
    sort -k1.6,1.7 {ped} > {output}
    """.format(ped=ped, output='{path}Ordered_{name}.ped'.format(path=input_path, name=species_year))
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

#Prep: input population as FID (first collum) -> ROH_Ready.ped 
def Prep_ped_pop(ped: str, species_year: str, output_path: str):
    """input population as FID (first collum)"""
    inputs={'ordered_ped': ped}
    outputs={'ROH_ready_ped': '{path}ROH_ready_{name}.ped'.format(path=output_path, name=species_year)}
    options={
    'cores': 1,
    'memory': '100g',
    'walltime': '10:00:00'
    }
    spec="""
    awk '{{new_first_col=substr($1, 9); $1=new_first_col; print}}' {ped} > {output}

    """.format(ped=ped, output='{path}ROH_ready_{name}.ped'.format(path=output_path, name=species_year))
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
    output_filename = 'ROH_ready_{}.map'.format(species_year)
    outputs = {'ROH_ready_map': output_path + output_filename}
    options = {'cores': 1, 'memory': '16g'}

    spec = """
    awk 'NR==FNR{{a[$1]=$2; next}} {{ $1=a[$1] }}1' {txt} {map} > {output}
    """.format(map=map, txt=mapping_txt, output=output_path + output_filename)

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)