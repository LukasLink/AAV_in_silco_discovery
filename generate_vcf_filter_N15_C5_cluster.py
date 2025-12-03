import math
import numpy as np
import pandas as pd
import re #for extracting strings in brackets
import pathlib
from pathlib import Path
import time
import os
import subprocess
import glob
import resource
import sys
import argparse
import datetime

start_time = time.time() #start timer for counting total runtime of programm
class Error(Exception):
    """Base class for other exceptions"""
    pass

class InputError(Error):
    pass

def dir_path(string):
    if os.path.isdir(string):
        return string
    else:
        raise NotADirectoryError(string)
#Define The Argparser
parser = argparse.ArgumentParser()
parser.add_argument("-i", "--input", 
                    action ="store",
                    type=dir_path ,
                    required=True, 
                    help="Input master Directory also reffered to as BamDir")
parser.add_argument("-t", "--test", 
                    action ="store_true",
                    help="Run the Programm in test mode, only going through the first 3 itterations",
                    required=False)
parser.add_argument("-s", "--skip", 
                    action ="store",
                    type=str ,
                    default = "" ,
                    required=False, 
                    help="Set index of Runs to be skipped as a list, example: 1,5,13 (counting starts at 1!)")                    

args = parser.parse_args()

def get_skip_list (skip_str):
    if skip_str == "":
        skip_list = []
    else:
        try:
            skip_list = skip_str.split(",")
            skip_list = [int(x) for x in skip_list]
        except:
            raise InputError ("Incorrect input for --skip (-s)",skip_str)
    return skip_list


def run_filter_N15_C5 (candidates_df, bam_dir, skip_list, is_test, log_file):

    runs_list = candidates_df["Run"].tolist()
    references_list = candidates_df["Reference"].tolist()
    depth_list = candidates_df["Depth"].tolist()

    index = 1
    total_index = len(runs_list)
    
    for run, reference, depth in zip(runs_list, references_list, depth_list):
        
        
        start_run_time = time.time()
        #test case 
        if is_test and index > 3:
            continue
        
          
        folder_path = os.path.join(bam_dir, run)
        os.chdir(folder_path) 
        max_depth = str(float(depth) * 2 + 2000)
        bam_files= glob.glob("*.bam")
        reference_files= glob.glob("*.fa")  
            
        for bam_file in bam_files:
            reference_search = re.findall(reference, bam_file)
            if len(reference_search) > 0:
                    bam_file_path = os.path.join(folder_path, bam_file)
                    vcf_file = bam_file.replace(".bam","_freebayes_filtered_N15_C5_continuous.vcf")
                    
        for reference_file in reference_files:
            reference_search = re.findall(reference, reference_file)
            Variant_exclude = re.findall("Variant", reference_file)
            if len(Variant_exclude) > 0:
                continue
            if len(reference_search) > 0:
                    reference_file_path = os.path.join(folder_path, reference_file)

        output_file_path = os.path.join(folder_path, vcf_file)
        #string list for running the subprocess
        str_list = ["freebayes", 
                    "-f",
                    reference_file_path,
                    "-F",
                    "0.15",
                    "-C 5",
                    "--pooled-continuous",
                    bam_file_path,
                    "-v",
                    output_file_path]
        #Skip completed and taboo indices.
        if index in skip_list:
            new_line = "Skipped because of skip_list " + str(index) + " out of: " + str(total_index)
            log_file.write(new_line + "\n")
            log_file.flush()
            index += 1
            continue
        else:   
            #Run the subprocess        
            subprocess.run(str_list)
            
            
            new_line = "Completed:" + str(index) + " out of: " + str(total_index)
            log_file.write(new_line + "\n")
            log_file.flush()  
            end_run_time = time.time()
            run_time = round((end_run_time - start_run_time))
            temp_str = "Run_Reference: " + str(run) + "_" + str(reference) +" Time needed: " +str (run_time)
            log_file.write(temp_str + "\n")
            log_file.flush()
            
            #print("Completed:",index, "out of:",total_index)
            index += 1
    

#initiate the log file
Path(os.path.join(args.input, "Logs")).mkdir(parents=True, exist_ok=True)
log_file_path = Path(os.path.join(args.input, "Logs","generate_vcf_filter_N15_C5_cluter_log.txt"))
log_file = open(log_file_path, "a")
log_file.write("\n")
log_file.write("\n")
log_file.write("\n")
temp_str = "######################################   STARTING ATTEMPT AT:" + str(datetime.datetime.now())
log_file.write(temp_str + "\n")
log_file.flush()

bam_dir = Path(args.input)
candidates_path = os.path.join(args.input, "Results", "candidates.xlsx")
candidates_df = pd.DataFrame(pd.read_excel(candidates_path, engine='openpyxl'))
candidates_df = candidates_df[candidates_df['Run'].notna()]

skip_list = get_skip_list(args.skip)
run_filter_N15_C5 (candidates_df, bam_dir, skip_list, args.test, log_file)

end_time = time.time()
time_elapsed = round((end_time - start_time))
temp_str = "Total Runtime of Programm = " + str(time_elapsed)
log_file.write(temp_str + "\n")
log_file.flush()