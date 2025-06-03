from gwf import AnonymousTarget
import os

#PART 4

#POST prep ped and map. 

#OBS the script_gone.sh has been edited! 

#Running GONE as a Jack Knife (Part4).  

#Tempaltes: 

def write_parameters_file(maps: str, CMMB: str, HC: str, linux_path:str):
    """Create input parameters file, CMMB and HC being changeable in the workflow"""
    inputs={'maps': maps}
    outputs={'param_file': '{path}INPUT_PARAMETERS_FILE'.format(path=linux_path)
             }
    options={
    'cores': 1,
    'memory': '8g'
    }
    spec = """
    echo "PHASE=2" > {path}INPUT_PARAMETERS_FILE
    echo "cMMb={CMMB}" >> {path}INPUT_PARAMETERS_FILE
    echo "DIST=1" >> {path}INPUT_PARAMETERS_FILE
    echo "NGEN=2000" >> {path}INPUT_PARAMETERS_FILE
    echo "NBIN=200" >> {path}INPUT_PARAMETERS_FILE
    echo "MAF=0.00" >> {path}INPUT_PARAMETERS_FILE
    echo "ZERO=1" >> {path}INPUT_PARAMETERS_FILE
    echo "maxNCHROM=-99" >> {path}INPUT_PARAMETERS_FILE
    echo "maxNSNP=30000" >> {path}INPUT_PARAMETERS_FILE
    echo "hc={HC}" >> {path}INPUT_PARAMETERS_FILE
    echo "REPS=1000" >> {path}INPUT_PARAMETERS_FILE
    echo "threads=-99" >> {path}INPUT_PARAMETERS_FILE

    echo "Configuration file has been created: INPUT_PARAMETERS_FILE"
    """.format(CMMB=CMMB, HC=HC, path=linux_path)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def move_full_ped_and_map(map: str, ped: str, pop: str, CMMB: str, HC: str, linux_path:str, species_year:str):
    """Move species ped and map files to the Linux folder + rename files"""
    inputs={'map': map,
            'ped': ped}
    outputs={'placed_map': '{path}{pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC}.map'.format(CMMB=CMMB, HC=HC, path=linux_path, ped=ped, name=species_year, pop=pop),
             'placed_ped': '{path}{pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC}.ped'.format(CMMB=CMMB, HC=HC, path=linux_path, ped=ped, name=species_year, pop=pop)}
    options={
    'cores': 1,
    'memory': '8g'
    }
    spec = """
    cp -r {ped} {path}
    mv {path}{pop}_snp_maf_{name}.ped {path}{pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC}.ped
    cp -r {map} {path}
    mv {path}{pop}_snp_maf_{name}.map {path}{pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC}.map
    """.format(CMMB=CMMB, HC=HC, path=linux_path, ped=ped, name=species_year, map=map, pop=pop)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def run_GONE(map: str, ped: str, pop: str, CMMB: str, HC: str, linux_path:str, species_year:str, results_path:str, TEMP:str):
    """RUNNING GONE on the full ped and map file"""
    inputs={'map': map,
            'ped': ped}
    outputs={'timefile': '{path}timefile_{pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC}'.format(CMMB=CMMB, HC=HC, path=results_path,name=species_year, pop=pop), 
             'seedfile': '{path}seedfile_{pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC}'.format(CMMB=CMMB, HC=HC, path=results_path,name=species_year, pop=pop),
             'outfileHWD': '{path}outfileHWD_{pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC}'.format(CMMB=CMMB, HC=HC, path=results_path,name=species_year, pop=pop),
             'OUTPUT': '{path}OUTPUT_{pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC}'.format(CMMB=CMMB, HC=HC, path=results_path,name=species_year, pop=pop),
             'Output_Ne': '{path}Output_Ne_{pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC}'.format(CMMB=CMMB, HC=HC, path=results_path,name=species_year, pop=pop),
             'Output_d2': '{path}Output_d2_{pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC}'.format(CMMB=CMMB, HC=HC, path=results_path,name=species_year, pop=pop)
             }
    options={
    'cores': 8,
    'memory': '22g',
    'walltime': '10:00:00' 
    }
    spec = """
    #RUNNING GONE
    cd /faststorage/project/EcoGenetics/people/Nathalie/1_Project/scripts/4part_scripts/LinuxV1/
    bash script_GONE.sh {pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC}
    
    #Move files to the results_folder
    mv {path}timefile {results_path}timefile_{pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC}
    mv {path}outfileHWD {results_path}outfileHWD_{pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC}
    mv {path}seedfile {results_path}seedfile_{pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC}
    
    mv {path}OUTPUT_{pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC} \
    {path}Output_Ne_{pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC} \
    {path}Output_d2_{pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC} \
    {results_path} 
    rm -r {TEMP}
    """.format(CMMB=CMMB, HC=HC, path=linux_path, name=species_year, pop=pop, results_path=results_path, TEMP=TEMP)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)





def run_Jack_knife_GONE(Ne: str, d2: str, excluded_individual:int, pop: str, CMMB: str, HC: str, linux_path:str, species_year:str, results_path:str, TEMP:str):
    """RUNNING GONE on a subset of samples in the ped file_excluding the indivudual at line ?"""
    inputs={'Ne': Ne,
            'd2': d2}
    outputs={'timefile': '{path}timefile_{pop}{ID}_snp_maf_{name}_cmmb{CMMB}_hc{HC}'.format(CMMB=CMMB, HC=HC, path=results_path,name=species_year, pop=pop, ID=excluded_individual), 
             'seedfile': '{path}seedfile_{pop}{ID}_snp_maf_{name}_cmmb{CMMB}_hc{HC}'.format(CMMB=CMMB, HC=HC, path=results_path,name=species_year, pop=pop, ID=excluded_individual),
             'outfileHWD': '{path}outfileHWD_{pop}{ID}_snp_maf_{name}_cmmb{CMMB}_hc{HC}'.format(CMMB=CMMB, HC=HC, path=results_path,name=species_year, pop=pop, ID=excluded_individual),
             'OUTPUT': '{path}OUTPUT_{pop}{ID}_snp_maf_{name}_cmmb{CMMB}_hc{HC}'.format(CMMB=CMMB, HC=HC, path=results_path,name=species_year, pop=pop, ID=excluded_individual),
             'Output_Ne': '{path}Output_Ne_{pop}{ID}_snp_maf_{name}_cmmb{CMMB}_hc{HC}'.format(CMMB=CMMB, HC=HC, path=results_path,name=species_year, pop=pop, ID=excluded_individual),
             'Output_d2': '{path}Output_d2_{pop}{ID}_snp_maf_{name}_cmmb{CMMB}_hc{HC}'.format(CMMB=CMMB, HC=HC, path=results_path,name=species_year, pop=pop, ID=excluded_individual)
             }
    options={
    'cores': 8,
    'memory': '18g',
    'walltime': '10:00:00' 
    }
    spec = """
    cd /faststorage/project/EcoGenetics/people/Nathalie/1_Project/scripts/4part_scripts/LinuxV1/ 

    #Create a "new" ped file, containing one less individual (defined by ID = the line is removed) 
    sed '{ID}d' {pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC}.ped > temp_file.ped && mv temp_file.ped {pop}{ID}_snp_maf_{name}_cmmb{CMMB}_hc{HC}.ped

    #renaming the map file to fit the new ped file. 
    cp -r {pop}_snp_maf_{name}_cmmb{CMMB}_hc{HC}.map {pop}{ID}_snp_maf_{name}_cmmb{CMMB}_hc{HC}.map
    
    #RUNNING GONE 
    bash script_GONE.sh {pop}{ID}_snp_maf_{name}_cmmb{CMMB}_hc{HC}
    
    #Move files to the results_folder
    mv {path}OUTPUT_{pop}{ID}_snp_maf_{name}_cmmb{CMMB}_hc{HC} \
    {path}Output_Ne_{pop}{ID}_snp_maf_{name}_cmmb{CMMB}_hc{HC} \
    {path}Output_d2_{pop}{ID}_snp_maf_{name}_cmmb{CMMB}_hc{HC} \
    {results_path} 

    mv {path}timefile {results_path}timefile_{pop}{ID}_snp_maf_{name}_cmmb{CMMB}_hc{HC}
    mv {path}outfileHWD {results_path}outfileHWD_{pop}{ID}_snp_maf_{name}_cmmb{CMMB}_hc{HC}
    mv {path}seedfile {results_path}seedfile_{pop}{ID}_snp_maf_{name}_cmmb{CMMB}_hc{HC}
    rm -r {TEMP}
    """.format(CMMB=CMMB, HC=HC, path=linux_path, name=species_year, pop=pop, results_path=results_path, TEMP=TEMP, ID=excluded_individual)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

##OLD VERSION 
# def remove_all_files_of_type(file_ending: str, file_ending2: str, Prerequisite: str, path: str, run_info:str):
#     """Remove all files with file ending and file_rending2, once prerequisite is completed"""
#     inputs={'Prerequisite:':  Prerequisite}
#     outputs={'given_outputs':  '{path}RUN_LOG.txt'.format(path=path)}
#     options={
#     'cores': 1,
#     'memory': '8g'
#     }
#     spec = """
#     cd {path}
#     find . -name "*.{file_ending}" -type f -delete
#     find . -name "*.{file_ending2}" -type f -delete
#     echo "{run_info} completed, temp map & ped removed" >> {path}RUN_LOG.txt

#     """.format(path=path, file_ending=file_ending, file_ending2=file_ending2, run_info=run_info)
#    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

def remove_all_files_of_type(file_ending: str, file_ending2: str,\
                              Prerequisite: str, path: str, run_info:str,
                              results_path:str):
    """Remove all files with file_ending and file_rending2, once prerequisite is completed"""
    inputs={'Prerequisite:':  Prerequisite}
    outputs={'given_outputs':  '{path}RUN_LOG.txt'.format(path=path)}
    options={
    'cores': 1,
    'memory': '8g'
    }
    spec = """
    cd {path}
    find . -name "*.{file_ending}" -type f -delete
    find . -name "*.{file_ending2}" -type f -delete
    rm {path}INPUT_PARAMETERS_FILE
    echo "{run_info} completed, temp map & ped removed \
        RESULTS IN: {results_path} " >> {path}RUN_LOG.txt

    """.format(path=path, file_ending=file_ending, file_ending2=file_ending2, \
                run_info=run_info, results_path=results_path)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)





##Not jet used. 
    
# def move_a_list_objects(given_outputs: str, Prerequisite: str, start_path: str, end_path: str, objects: list, TEMPfolder: str):
#     """Move a list of object - halt until prerequisite: str, is done """
#     inputs={'objects': objects,
#             'Prerequisite:':  Prerequisite}
#     outputs={'given_outputs': given_outputs}
#     options={
#     'cores': 1,
#     'memory': '8g'
#     }
#     spec = """

#     cd {start_path}
#     mv {objs} {end_path} 

#     """.format(start_path=start_path, end_path=end_path, objs=' '.join(objects), TEMPfolder=TEMPfolder)
#     return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)
