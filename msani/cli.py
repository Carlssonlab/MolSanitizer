"""
MolSanitizer in a standalone mode.
"""

from msani import __version__

import pathlib
import os
import time
import sys
import logging
import shlex

from pandas import DataFrame, read_csv  # only what you use
from rdkit import Chem, rdBase

from msani.io import parsers, loggers
from msani.io.readers import (
    detect_input_compression, detect_input_separator, validate_input_chunk,
)
from msani.api import Msani  

logger = logging.getLogger('msani')

version_text = f"""Python version: {sys.version.split('|')[0]}
MolSanitizer version: {__version__}
RDKit version: {rdBase.rdkitVersion}"""

logo=r""" __  __         _  _____                _  _    _                 
|  \/  |       | |/  ___|              (_)| |  (_)                
| .  . |  ___  | |\ `--.   __ _  _ __   _ | |_  _  ____ ___  _ __ 
| |\/| | / _ \ | | `--. \ / _` || '_ \ | || __|| ||_  // _ \| '__|
| |  | || (_) || |/\__/ /| (_| || | | || || |_ | | / /|  __/| |   
\_|  |_/ \___/ |_|\____/  \__,_||_| |_||_| \__||_|/___|\___||_|   
"""

# Rows parsed and processed at a time; this bounds peak memory independently
# of the input size.
READ_CHUNK_SIZE = 10_000


def process_enamine_name(chunk):
    # Split the 'smiles' column by space
    chunk['smiles'] = chunk['smiles'].apply(lambda x: x.split()[0])
    return chunk

def apply_processes(chunk, processor, rejected_file, metal_error_file=None):
    chunk = processor.run(chunk, rejected_file, metal_error_file)
    return chunk

def log_step_time(elapsed_time, step):
    hours, remainder = divmod(elapsed_time, 3600)
    minutes, seconds = divmod(remainder, 60)
    if hours != 0:
        print(f"Step {step} took {int(hours):02}:{int(minutes):02}:{int(seconds):02} hours to complete.")
    elif minutes != 0:
        print(f"Step {step} took {int(minutes):02}:{int(seconds):02} minutes to complete.")
    else:
        print(f"Step {step} took {elapsed_time:.2f} seconds to complete.")

def log_execution_time(start_time, is_test):
    if not is_test:
        elapsed_time = time.time() - start_time
        minutes, seconds = divmod(elapsed_time, 60)
        if minutes != 0:
            print(f"MolSanitizer took {int(minutes):02}:{int(seconds):02} minutes to complete.")
        else:
            print(f"MolSanitizer took {elapsed_time:.2f} seconds to complete.")

def get_output_files(args, input_file_path, remove_existing=True):
    if args.prefix:
        output_file = f"{args.prefix}_clean.txt"
        rejected_file = f"{args.prefix}_rejected.txt"
    else:
        output_file = pathlib.Path(f"{input_file_path.stem}_clean{input_file_path.suffix}")
        rejected_file = pathlib.Path(f"{input_file_path.stem}_rejected{input_file_path.suffix}")

    if remove_existing and os.path.exists(output_file):
        os.remove(output_file)

    return output_file, rejected_file

def get_metal_error_file(args, input_file_path=None):
    """Where unsupported metal records go: --metal_error_file if given, else
    named after the prefix or input file (msani_metal_error.smi for -s)."""
    if args.metal_error_file:
        return pathlib.Path(args.metal_error_file)
    if input_file_path is None:
        return pathlib.Path('msani_metal_error.smi')
    if args.prefix:
        return pathlib.Path(f"{args.prefix}_metal_error.smi")
    return pathlib.Path(f"{input_file_path.stem}_metal_error.smi")

def read_input_file(input_file, is_extended, is_synthon):
    compression = detect_input_compression(input_file)
    if compression:
        logger.info(f'Using {compression} compression for input')

    read_options = {
        'header': None,
        'chunksize': READ_CHUNK_SIZE,
        'compression': compression,
    }

    if is_synthon:
        logger.info('Using Synthon format for parsing')
        return read_csv(
            input_file,
            sep=r'\s+',
            names=['smiles', 'ids', 'longname'],
            usecols=[0, 1, 2],
            dtype={'smiles': str, 'ids': str, 'longname': str},
            **read_options,
        )
    separator = '\t' if is_extended else detect_input_separator(input_file, compression)
    if is_extended:
        logger.info('Using Extended SMILES format for parsing')
    elif separator == '\t':
        logger.info('Detected tab-separated input; CXSMILES extensions will be preserved')
    return read_csv(
        input_file,
        sep=separator,
        engine='c',
        names=['smiles', 'ids'],
        usecols=[0, 1],
        dtype={'smiles': str, 'ids': str},
        **read_options,
    )
    
def process_files(processor: Msani, args):
    if args.standardize:
        logger.warning('standardize predictor format preparation selected. Will skip all other flags and only standardize the molecules using RDKit default functions.')

    progress_file = getattr(args, 'resume', None)
    if progress_file and len(args.input_files) != 1:
        logger.error('--resume needs exactly one input file.')
        sys.exit(2)

    metal_error_files = set()
    for input_file in args.input_files:
        input_file_path = pathlib.Path(input_file)
        logger.info(f'Processing: {input_file}')

        output_file, rejected_file = get_output_files(
            args, input_file_path, remove_existing=not progress_file)
        metal_error_file = get_metal_error_file(args, input_file_path)
        outputs = [output_file, rejected_file, metal_error_file]
        if progress_file:
            from msani.io import resume

            def read_chunks():
                with read_input_file(input_file, args.extended, args.synthon) as chunks:
                    offset = 0
                    for chunk in chunks:
                        validate_input_chunk(chunk, input_file, offset)
                        offset += len(chunk)
                        yield chunk

            chunks_done = resume.prepare(progress_file, input_file, outputs,
                                         READ_CHUNK_SIZE, read_chunks)
        else:
            chunks_done = 0
            if os.path.exists(rejected_file): os.remove(rejected_file)
            # Clear a stale file once per run, so inputs sharing a name all append.
            if metal_error_file not in metal_error_files:
                metal_error_file.unlink(missing_ok=True)
        metal_error_files.add(metal_error_file)
        
        with read_input_file(input_file, args.extended, args.synthon) as df_input:
            record_offset = 0
            processed = 0
            for step, chunk in enumerate(df_input, start=1):
                if step <= chunks_done:
                    # Finished by the interrupted run; its output is kept.
                    record_offset += len(chunk)
                    continue
                validate_input_chunk(chunk, input_file, record_offset)
                record_offset += len(chunk)
                processed += 1
                new_start_time = time.time()
                chunk = apply_processes(chunk, processor, rejected_file, metal_error_file)
                if not chunk.empty:
                    if args.synthon and not(args.standardize):
                        chunk.to_csv(output_file,
                                     index=False,
                                     mode='a',
                                     columns=['smiles', 'ids', 'longname'],
                                     header=False,
                                     sep=' ')
                    else:
                        chunk.to_csv(output_file,
                                     index=False,
                                     mode='a',
                                     columns=['smiles', 'ids'],
                                     header=False,
                                     sep=' ')

                if args.gen3d:
                    from msani.conformers import conformers
                    conformers.gen_conf_chunk(chunk, args, input_file_path.stem)

                if progress_file:
                    resume.write_progress(progress_file, step, READ_CHUNK_SIZE,
                                          os.path.getsize(input_file), outputs)

                if not args.test:
                    if processed == 1:
                        time_step1 = time.time()-new_start_time
                    # Only log time for step 1 if there are more than 1 chunk, otherwise it will be logged in the whole program level
                    if processed == 2:
                        log_step_time(time_step1, step - 1)
                        log_step_time(time.time()-new_start_time, step)
                    elif processed > 2:
                        log_step_time(time.time()-new_start_time, step)


def process_smiles(processor: Msani, args):
    rejected_file = "msani_rejected.txt"
    smiles_list, mols, names = [], [], []
    for idx, smiles in enumerate(args.smiles):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            logger.error(f"Invalid SMILES: {smiles}")
            return
        if mol.HasProp('_Name'): name = str(mol.GetProp('_Name')) 
        else: name = str(idx + 1)  # Use index as name if no _Name property
        smiles_list.append(smiles)
        mols.append(mol)
        names.append(name)
    chunk = DataFrame({'smiles': smiles_list, 'ids': names, 'mol': mols})
    metal_error_file = get_metal_error_file(args)
    metal_error_file.unlink(missing_ok=True)
    
    chunk = apply_processes(chunk, processor, rejected_file, metal_error_file)

    if args.gen3d:
        from msani.conformers import conformers
        if os.path.exists('db2/0.db2'): os.remove('db2/0.db2') # 0 is the default name
        conformers.gen_conf_chunk(chunk, args)
    
    print('Processed SMILES:')
    for _, row in chunk.iterrows():
        print(f"{row['smiles']} {row['ids']}")

def clean_data(args):
    start_time = time.time()
    rdkit_version = rdBase.rdkitVersion
    logger.info(f'RDKit version: {rdkit_version}') 
    processor = Msani(
        removesalts=args.removesalts, custom= args.custom, unwanted=args.unwanted,
        pains=args.pains, ha=args.ha, logp=args.logp, hba=args.hba, hbd=args.hbd, 
        mw=args.mw, tpsa=args.tpsa, fsp3=args.fsp3,
        chiral = args.chiral,
        tautomers=args.tautomers, extended_tautomers=args.extended_tautomers, taurdkit=args.taurdkit,
        neutralize=args.neutralize, stereoisomers=args.stereoisomers, 
        max_stereoisomers=args.max_isomers, protonation=args.protonation, pH=args.pH, 
        pH_range=args.pH_range, numcores=args.numcores, randomSeed=args.randomSeed, 
        stereo_timeout=args.stereo_timeout, useCorina= (args.method == 'corina'),
        corinaPath=args.corinaPath, standardize=args.standardize,
        protonation_library=args.protlib, tautomer_library=args.taulib,  
        debug=args.debug, metal=args.metal, metal_max_variants=args.metal_max_variants,
        metal_max_combinations=args.metal_max_combinations,
        salt_library=args.saltlib)
    with processor:
        if args.smiles:
            process_smiles(processor, args)
        elif args.input_files:
            process_files(processor, args)

    log_execution_time(start_time, args.test)



def generateCustomTemplate(args, filename):
    """Generate the custom template for substructure filtering 
    by copying the default template to the current directory.
    """
    import pkgutil
    data = pkgutil.get_data('msani', f'Data/{filename}')
    if data is None:
        raise FileNotFoundError(f"Could not find Data/{filename} inside the binary.")
    if filename == 'argument_config.yaml': output_filename = 'config.yaml'
    else: output_filename = f"{args.prefix}.txt" if args.prefix else filename
    with open(output_filename, 'wb') as f:
        f.write(data)

    if not args.test:
        print(f"Generated template file: {output_filename}")

def main():
    from msani.config import dispatch
    if dispatch(sys.argv[1:]):
        return
    if os.getenv('SLURM_JOB_ID') is None: print(logo)
    if len(sys.argv) == 1:
        print(version_text)
        print("No arguments provided. Use -h or --help for usage instructions.")
        sys.exit(0)
    args = parsers.parseArguments(sys.argv[1:])
    if args.version:
        print(version_text)
        return
   
    if args.create_custom or args.create_protlib or args.create_taulib or args.create_saltlib or args.create_torsion or args.create_config:
        if args.create_custom:
            generateCustomTemplate(args, filename = 'filter_out.txt')
        if args.create_protlib:
            generateCustomTemplate(args, filename = 'ionizations_v3.txt')
        if args.create_taulib:
            generateCustomTemplate(args, filename = 'tautomers_v3.txt')
        if args.create_saltlib:
            generateCustomTemplate(args, filename = 'salt_stripping.txt')
        if args.create_torsion:
            generateCustomTemplate(args, filename = 'custom_torsion_templates.txt')
        if args.create_config:
            generateCustomTemplate(args, filename = 'argument_config.yaml')
        print("MolSanitizer templates have been generated. The program exits normally.")
        
    else:
        args = parsers.Sanitycheck(args)
        if args.input_files is not None and args.smiles is None:
            input_path = pathlib.Path(args.input_files[0])
            if args.prefix is not None: log_file = f'{args.prefix}.log' 
            else: log_file = pathlib.Path(f"{input_path.stem}.log")
        else: log_file = 'msani.log'
        loggers.setup_logger(log_file)
        original_command = ' '.join(shlex.quote(arg) for arg in sys.argv)
        logger.info(f"#######  STARTING MOLSANITIZER {__version__}  #######")
        logger.info(f"{original_command}")    
        loggers.arguments(args)
        loggers.protonation_notice(args)
        clean_data(args)
        logger.info(f"***********  MOLSANITIZER FINISHED  ***************")

if __name__=="__main__":
    main()
