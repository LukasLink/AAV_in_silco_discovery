'''
This Programm will analyze Summaries Based on the Coverage criteria
Required Input:
    -i Directory containing summaries (path or string)
        example: "-i /home/path/to/summaries"
    -o Directory where output will be saved (path or string)
        example: "-o /home/path/to/output"
    -n Name of the species to be checked (string)
        example: "Adeno-associated"
Optional Input: 
    -m minimum number of reads necessary for processing (int)
        example: "-m 10"
        default= 4
    -b list of bins to be checked for the minimum number of reads (list)
        example: "-b [1,2,5,8]"
        default: [12,13,14,15,16,17,18,19,20,21,22,23,24,25]
    -r range of bins to be checked for the minimum number of reads (str)
        example: "-r 12-20
        default: 12-25
    -d delete after analyzing has finished
        default: False
'''
#Neccessary Imports
import math
import numpy as np
import pandas as pd
import re #for extracting strings in brackets
import pathlib
from pathlib import Path
import time
import os
import argparse
import glob

#New Exeptions
class Error(Exception):
    """Base class for other exceptions"""
    pass

class InputError(Error):
    def __init___(self,dErrorArguments):
        Exception.__init__(self,"my exception was raised with arguments {0}".format(dErrArguments))
        self.dErrorArguments = dErrorArguements
class SearchError(Error):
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
                    help="Input directory containing all of the .summary files to be analyzed")
parser.add_argument("-o", "--output", 
                    action ="store",
                    type=dir_path ,
                    required=True, 
                    help="Output directory where the dataframe will be stored")
parser.add_argument("-n", "--name", 
                    action ="store",
                    type=str ,
                    required=True, 
                    help="Name of the Species of Interest")
parser.add_argument("-m", "--minimum", 
                    action ="store",
                    type=int ,
                    required=False, 
                    help="Minimum number of Reads a bin should have to be considered a candidate. default is 4")
parser.add_argument("-d", "--delete", 
                    action ="store_true",
                    help="Delete all summaries from download directory after analyzation has finished")
#either set -b or -r but not both
exclusive_group = parser.add_mutually_exclusive_group()
exclusive_group.add_argument("-b", "--bins", 
                    action ="store",
                    type=str ,
                    required=False, 
                    default="10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25",
                    help="List of Bins to be checked for minimum number of reads in the form '4,5,8,9'. default are bins 12 to 25 (bin counting starts with 1 not 0)")
exclusive_group.add_argument("-r", "--range", 
                    action ="store",
                    type=str ,
                    required=False,
                    default="10-25",
                    help="List of Bins to be checked for minimum number of reads in the form 13-18. default are bins 12 to 25 (bin counting starts with 1 not 0)")

args = parser.parse_args()

if args.minimum >= 4095:
    raise InputError ("Minimum Set too high, maximum input value = 4095")

def convert_argument_to_list (argument_r,argument_b):
    '''
    Funktion which takes both the range, and bin type of input, and returns
    whichever one has been changed from it's default value in form of a list. 
    or the default value in form of a list, if neither has been changed. 
    '''
    default_list = [10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25]
    return_list = default_list
    try:
        argument_r_list = argument_r.split("-")
        argument_r_list = [int(x) for x in argument_r_list]
    except:
        raise InputError ("Incorrect Input :", argument_r)
    
    if len(argument_r_list) != 2:
        raise InputError ("Incorrect Input :", argument_r)
    if argument_r_list[0] >= argument_r_list[1]:
        raise InputError ("Wrong Order of ranges :", argument_r)
    if argument_r_list[1] > 25:
        raise InputError ("Range out of Bounds, max value = 25 :", argument_r)
    if argument_r_list[0] < 1:
        raise InputError ("Range out of Bounds, min value = 1", argument_r)
    #turn format of 12-25 into [12,13,14,....]
    new_list = []
    for counter in range(argument_r_list[0],argument_r_list[1]+1):
        new_list.append(counter)
    argument_r_list = new_list
    


    try:
        argument_b_list = argument_b.split(",")
        argument_b_list = [int(x) for x in argument_b_list]
        argument_b_list.sort()
    except:
        raise InputError ("Incorrect Input :", argument_b)
    
    if len(argument_b_list) != len(set(argument_b_list)):
        raise InputError ("Duplicates in list :", argument_b)
    if argument_b_list[len(argument_b_list)-1] > 25:
        raise InputError ("Range out of Bounds, max value = 25 :", argument_b)
    if argument_b_list[0] < 1:
        raise InputError ("Range out of Bounds, min value = 1", argument_b)
    if default_list != argument_r_list:
        return_list = argument_r_list
    if default_list != argument_b_list:
        return_list = argument_b_list
    return return_list
        


def convert_minimum_read_count_to_excluded_character_list(minimum_read_count):
    '''
    Serratus Summary files display the coverage as a 25 character cartoon, each character
    corresponds to a range of read counts.
    _  =  0 - 0
    .  =  1 - 1
    :  =  2 - 3
    u  =  4 - 7
    w  =  8 - 15
    a  =  16 - 31
    o  =  32 - 63
    m  =  64 - 127
    U  =  128 - 255
    W  =  256 - 511
    A  =  512 - 1023
    O  =  1024 - 2047
    M  =  2048 - 4095
    ^  =  4096+

    This function generates of a list of characters which are excluded under the current
    read minimum
    '''
    char_string = "_.:uwaomUWAOM^"
    read_minimum_list = [0,1,2,4,8,16,32,64,128,256,512,1024,2048,4096]
    excluded_char_list = []
    for char, read_minimum in zip(char_string,read_minimum_list):
        if read_minimum < minimum_read_count:
            excluded_char_list.append(char)
    return excluded_char_list
        

def read_files(folder_path, species_name, too_low_coverage_characters, bin_list):
    '''
    goes through all summary files and returns a list of all runs
    and their corresponding line in the summary file,
    which pass the selection criteria.
    '''
    os.chdir(folder_path) 
    summary_files= glob.glob("*.summary") 
    usable_lines = []
    usable_runs = []


    for file_name in summary_files:       
        with open(os.path.join(folder_path, file_name), 'r') as file:
            
            run = file_name.replace(".summary","")
            lines = file.readlines()
            AAV_lines = []
            
            for line in lines:
                if (re.search("seqcvg", line, re.IGNORECASE) != None) and (re.search(species_name, line, re.IGNORECASE) != None):
                    AAV_lines.append(line)
            for AAV_line in AAV_lines:
                cvg_cartoon = re.findall(r'seqcvg=(.*?);', AAV_line)[0]
                
                #get only the part of the genome which is of interest
                check_cartoon = []
                for index in bin_list:
                    check_cartoon.append(cvg_cartoon[index-1])                

                usable = True
                for character in check_cartoon:
                    if character in too_low_coverage_characters:
                        usable = False
                if usable == True:
                    usable_lines.append(AAV_line)
                    usable_runs.append(run)
    return (usable_runs, usable_lines)


def make_df_from_summary_lines (run_list, usable_summary_lines):
    #seqcvg=_.____________.__________;seq=NC_008030.1;score=3;pctid=87;depth=0.0;aln=2;glb=2;len=190054;family=Poxviridae;name=Nile crocodilepox virus;
    cvg_cartoon_list = []
    reference_list = []
    score_list = []
    name_list = []
    avg_alignment_identitiy_list = []
    depth_list = []
    bowtie2_alignments_list = []
    global_aln_list = []
    length_list = []
    
    for line in usable_summary_lines:
        
        cvg_cartoon = re.findall(r'seqcvg=(.*?);', line)[0]
        reference = re.findall(r'seq=(.*?);', line)[0]
        score = re.findall(r'score=(.*?);', line)[0]
        name = re.findall(r'name=(.*?);', line)[0]
        avg_alignment_identitiy = re.findall(r'pctid=(.*?);', line)[0]
        depth = re.findall(r'depth=(.*?);', line)[0]
        bowtie2_alignment = re.findall(r'aln=(.*?);', line)[0]
        global_alignment = re.findall(r'glb=(.*?);', line)[0]
        length = re.findall(r'len=(.*?);', line)[0]
        
        cvg_cartoon_list.append(cvg_cartoon)
        reference_list.append(reference)
        score_list.append(score)
        name_list.append(name)
        avg_alignment_identitiy_list.append(avg_alignment_identitiy)
        depth_list.append(depth)
        bowtie2_alignments_list.append(bowtie2_alignment)
        global_aln_list.append(global_alignment)
        length_list.append(length)
        
    data = {"Run":run_list,
            "Reference":reference_list, 
            "Score":score_list,
            "Coverage_cartoon":cvg_cartoon_list,
            "Name":name_list,
            "Avg_aln_identity":avg_alignment_identitiy_list,
            "Depth":depth_list,
            "Bowtie2_aln":bowtie2_alignments_list,
            "Global_aln":global_aln_list,
            "Length":length_list}
    
    temp_df = pd.DataFrame(data)
    return temp_df

def delete_summaries(folder_path):
    os.chdir(folder_path) 
    summary_files = glob.glob("*.summary")

    for summary_file in summary_files:
        delete_path = os.path.join(folder_path,summary_file)
        os.remove(delete_path)

exclude_chars_list = convert_minimum_read_count_to_excluded_character_list(args.minimum)
bin_list = convert_argument_to_list(args.range, args.bins)
usable_tupel = read_files(args.input, args.name, exclude_chars_list, bin_list)
output_df = make_df_from_summary_lines(usable_tupel[0],usable_tupel[1])
if usable_tupel[0] == []:
    raise SearchError("No Results for selected criteria")

Path(os.path.join(args.output, "Results")).mkdir(parents=True, exist_ok=True)
os.chdir(os.path.join(args.output, "Results")) 
output_df.to_excel("candidates.xlsx")

if args.delete == True:
    delete_summaries(args.input)

