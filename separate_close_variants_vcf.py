# Imports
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
from collections import Counter
import datetime
import argparse

#start the timer
start_time = time.time()

#Defining classes and functions
class Error(Exception):
    """Base class for other exceptions"""
    pass

class IncorrectFrequencyOrderError(Error):
    """Raised when the lower frequency is bigger than the higher"""
    pass

class NotTwoFrequenciesError(Error):
    """Raised when the the number of frequencies is not 2"""
    pass
class MulitpleFrequenciesMatchingCriteria(Error):
    """Raised when the the number of frequencies is not 2"""
    pass

class MulitpleFrequenciesMatchingCriteria(Error):
    """Raised when the the number of frequencies is not 2"""
    pass
class IndexOutOfRange(Error):
    """Raised when the the number of frequencies is not 2"""
    pass
class Testing(Error):
    """Raised when the the number of frequencies is not 2"""
    pass
class InputError(Error):
    pass

#Define a path method
def dir_path(string):
    if os.path.isdir(string):
        return string
    else:
        raise NotADirectoryError(string)

#start the parser and collect the arguments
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

# read vcf file to lines
def read_VCF_file_to_lines(file_path):    
      
    with open(file_path, 'r') as file:

        lines = file.readlines()
        
            
    return lines

def find_duplicate_indices(sequence,item):
    start_at = -1
    location_list = []
    while True:
        try:
            location = sequence.index(item,start_at+1)
        except ValueError:
            break
        else:
            location_list.append(location)
            start_at = location
    return location_list

def get_freq_list_of_lists_of_tuples (dataframe):
    freq_list_of_lists_of_tuples = []
    fq_list = dataframe["freq_range"].tolist()
    for comma_element in fq_list:
        temp_list = []
        comma_split_list = list(comma_element.split(","))
        
        for double_dot_element in comma_split_list:
            double_dot_split_list = list(double_dot_element.split(":"))
            
            #Raise some errors if the input is faulty
            if len(double_dot_split_list) != 2:
                raise NotTwoFrequenciesError
                
            lower_bound = float(double_dot_split_list[0])/100
            upper_bound = float(double_dot_split_list[1])/100
            
            if not(lower_bound < upper_bound):
                raise IncorrectFrequencyOrderError
            
            
            temp_list.append((lower_bound,upper_bound))
            
        freq_list_of_lists_of_tuples.append(temp_list)
    return freq_list_of_lists_of_tuples

def extend_list_in_dict (dictionary, key, value):
    temp_list = dictionary.get(key)
    temp_list.append(value)
    dictionary[key] = temp_list
    return dictionary
def update_dict_tab_seperated (line, key_list, dictionary):
    line_tab_split_list = list(line.split("\t"))
    for key, value in zip(key_list, line_tab_split_list):
        value = value.replace("	","")
        dictionary.update(extend_list_in_dict(dictionary, key, value))
    return dictionary

def update_dict_semicolon_seperated (line, key_list, dictionary):
    line_split_by_semicolon_list = list(line.split(";"))
    #the first column still contains the tab_seperated data which needs to be removed
    tab_seperated_list = list(line_split_by_semicolon_list[0].split("\t"))
    line_split_by_semicolon_list[0]=tab_seperated_list[len(tab_seperated_list)-1]
    #the last column is removed to avoid problems. 
    tab_seperated_list = list(line_split_by_semicolon_list[len(line_split_by_semicolon_list)-1].split("\t"))
    line_split_by_semicolon_list[len(line_split_by_semicolon_list)-1]=tab_seperated_list[0]
    for key in key_list: 
        for column in line_split_by_semicolon_list:
            
            value = column.split("=")[1]
            potential_key = column.split("=")[0]
            
            if key == potential_key:
                
                dictionary.update(extend_list_in_dict(dictionary, key, value))
                break
                    
    return dictionary   

def update_dict_doubledot_seperated (line, key_list, dictionary):
    line_split_by_semicolon_list = list(line.split(";"))
    
    #only keep last element containing the doubledot split values + illumina + double dot keys
    last_colum = line_split_by_semicolon_list[len(line_split_by_semicolon_list)-1]
    #Split by tab and from this only keep the last element containing the doubledot split values
    last_colum = list(last_colum.split("\t"))
    value_str = last_colum[len(last_colum)-1]    
    value_list = value_str.split(":")
    
    #only keep the second last element containing the potential keys
    potential_key_str = last_colum[len(last_colum)-2]
    potential_key_list = potential_key_str.split(":")
    
    for potential_key, value in zip(potential_key_list, value_list):
        if potential_key in key_list:
            key = potential_key
            dictionary.update(extend_list_in_dict(dictionary, key, value))
        
    return dictionary
def get_frequencies (dataframe):
    AO_list = dataframe["AO"].tolist() # Alternate Observations
    RO_list = dataframe["RO"].tolist() # Refrence Observations
    
    RO_list = [float(x) for x in RO_list]
    
    frequency_list_of_lists = []
    
    for AO,RO in zip(AO_list,RO_list):
        AO_values_list = AO.split(",")
        AO_values_list = [float(x) for x in AO_values_list]
        total_obs = sum(AO_values_list) + RO
        frequency_run_list = []
        
        for i in range(len(AO_values_list)):
            frequency = AO_values_list[i]/total_obs
            frequency_run_list.append(frequency)
            
        frequency_list_of_lists.append(frequency_run_list)
            
    return frequency_list_of_lists
    
def turn_lines_into_df (lines):
    #create list of future columns
    Total_Columns_list = ["CHROM","POS","ID","REF","ALT","QUAL","FILTER","AB","ABP","AC",
                          "AF","AN","AO","CIGAR","DP","DPB","DPRA","EPP","EPPR",
                          "GTI","LEN","MEANALT","MQM","MQMR","NS","NUMALT","ODDS",
                          "PAIRED","PAIREDR","PAO","PQA","PQR","PRO","QA","QR","RO",
                          "RPL","RPP","RPPR","RPR","RUN","SAF","SAP","SAR","SRF","SRP","SRR","TYPE",
                          "GT","GL"]
    
    tab_seperated_list = ["CHROM","POS","ID","REF","ALT","QUAL","FILTER"]
        
    semicolon_seperated_list = ["AB","ABP","AC",
                          "AF","AN","AO","CIGAR","DP","DPB","DPRA","EPP","EPPR",
                          "GTI","LEN","MEANALT","MQM","MQMR","NS","NUMALT","ODDS",
                          "PAIRED","PAIREDR","PAO","PQA","PQR","PRO","QA","QR","RO",
                          "RPL","RPP","RPPR","RPR","RUN","SAF","SAP","SAR","SRF","SRP","SRR","TYPE"]
    
    doubledot_seperated_str = "GT:DP:QR:AO:QA:GL"
    doubledot_unique_list = ["GT","GL"]
    
    #Create dict with appropriate keys
    future_df_dict = {}
    for element in Total_Columns_list:
        future_df_dict[element] = []
        
    usable_part_of_document = False
    for line in lines:
        line = line.replace("\n","")
        #skip all lines containing a "#" -> only read lines actually containing data
        if usable_part_of_document == False:
            hastags = re.findall("#", line)
            if hastags == []:
                usable_part_of_document = True
            else:
                continue
        
        future_df_dict.update(update_dict_tab_seperated(line, tab_seperated_list, future_df_dict))
        future_df_dict.update(update_dict_semicolon_seperated(line, semicolon_seperated_list, future_df_dict))
        future_df_dict.update(update_dict_doubledot_seperated(line, doubledot_unique_list, future_df_dict))    
                                  
    df = pd.DataFrame(future_df_dict)    
    return df
                   


def get_good_positions_list_of_tupel_of_list_and_list(dataframe, list_of_tupels, log_file):
    '''
    Get a list of positions in the dataframe, which pass the frequency band filter.
    If the band filter has more than one entry, each entry in the returned list is a list for 
    each of the band filters. The second part of the tupel "list_of_allels" contains information 
    over which of the possible allels are chosen. 
    e.G.
    if the band filter list_of_tupels is [(1:2),(4:5)]
    the returned list has the format [(list_of_postions_1,list_of_allels_1),
                                        (list_of_positions_2,list_of_allels_1)]
    '''
    position_list = dataframe["POS"].tolist()
    ALT_list = dataframe["ALT"].tolist()
    TYPE_list = dataframe["TYPE"].tolist()
    REF_list = dataframe["REF"].tolist()
    
    observed_freq_list_of_lists = get_frequencies(dataframe)
    positions_list_of_lists = []
    for freq_tupel in list_of_tupels:
        #get the bounds for the top percentage
        top_lower_bound = list_of_tupels[len(list_of_tupels)-1][0]
        top_upper_bound = list_of_tupels[len(list_of_tupels)-1][1]
        #get the bounds for the tupel
        lower_bound = freq_tupel[0]
        upper_bound = freq_tupel[1]
        good_positions_list = []
        good_allels_list = []
        
        for position, freq_list, ALT_comma_joined, TYPE_comma_joined, REF in zip(position_list, 
                                                                                 observed_freq_list_of_lists, 
                                                                                 ALT_list,
                                                                                 TYPE_list,
                                                                                 REF_list):
            type_list = list(TYPE_comma_joined.split(","))
            alternate_list = list(ALT_comma_joined.split(","))
            
            #To solve the issue of complex polymorphisms having the wrong frequency, if there 2 or more
            #This if clause is needed to correct for that.
            '''
            Algorithm which calculates how many individual Nucleotides of a sequence would pass the filter, 
            by adding together the scores of all polymorphisms which have the same NT at this location. 
            If all NT pass: entire polymorphism passes
            If no NT pass: polymorphism doesn’t pass
            If one or more NT pass: 
                If another polymorphism at this location passed: don’t pass
                If no other polymorphism at this location passed: create SNPs for All NT which passed. 

            for element in range(0, len(string)):
                print(string[element])
            '''
            #use complex analyzer for all sites containing, complex, del, or ins
            check_list = ["complex", "ins", "del"]
            
            if len(type_list) > 1 and any(x in type_list for x in check_list):
                
                error_count = 0
                alternate_list_of_NT_state_list = []

                for freq, alternate in zip(freq_list, alternate_list):
                    NT_state_list = []

                    #Find out if we are dealing with an insertion or a delition
                    if len(alternate) != len(REF):
                        if len(alternate) > len(REF):
                            is_ins_del = "ins"
                            index_range = (len(REF),len(alternate))
                        else:
                            is_ins_del = "del"
                            index_range = (len(alternate),len(REF))
                    else: 
                        is_ins_del = "no"
                        index_range = (len(REF),len(alternate))
                    # Compare with reference
                    for index in range(0,index_range[0]):

                        if alternate[index] == REF[index]:
                            NT_state_list.append("ref")
                        else:
                            freq_sum = freq
                            for freq_2, alternate_2 in zip(freq_list, alternate_list):
                                #don't compare with self
                                if alternate_2 == alternate:
                                    continue
                                
                                #Add frequency of second allel if NT is same as first allel at position index.
                                try: 
                                    if alternate_2[index] == alternate[index]:
                                        freq_sum += freq_2
                                #If the two compared sequences are of different length (ins/del), 
                                #this except triggers and the frequency_sum is not changed. 
                                except IndexError:
                                    #This if condition should never trigger. 
                                    if len(alternate_2) == len(alternate):   
                                        temp_str = "Error in generating pass/fail list for NTs"
                                        log_file.write(temp_str + "\n")
                                        temp_str = "Pos: " + str(position) 
                                        log_file.write(temp_str + "\n")
                                        temp_str = "obs_Freq: " + str(freq_list) + " freq_criteraia: " + str(freq_tupel)
                                        log_file.write(temp_str + "\n")
                                        temp_str = "from :" + str(alternate_list) + " " + str(alternate_list_of_NT_state_list)
                                        log_file.write(temp_str + "\n")
                                        temp_str = "REF: " + str(REF)
                                        log_file.write(temp_str + "\n")
                                        temp_str = "Error when comparing :"+str(alternate)+"with :"+str(alternate_2)
                                        log_file.write(temp_str + "\n")
                                        temp_str ="at index: " + str(index)
                                        log_file.write(temp_str + "\n")
                                        log_file.flush()
                                        raise IndexOutOfRange
                                    
                            #Now we check if the condition is fullfilled with the new frequency
                            if (lower_bound < freq_sum <= upper_bound) or (top_lower_bound < freq_sum <= top_upper_bound):
                                NT_state_list.append("pass")
                            else:
                                NT_state_list.append("fail")
                    #If we have insertions and deletions this for loop get's triggered
                    for index in range(index_range[0],index_range[1]): 
                        freq_sum = freq
                        
                        
                        for freq_2, alternate_2 in zip(freq_list, alternate_list):
                            #don't compare with self
                            if alternate_2 == alternate:
                                continue
                            if is_ins_del == "del":
                                if len(alternate_2) <= len(alternate):
                                    freq_sum += freq_2
                            if is_ins_del == "ins":
                                if len(alternate_2) >= len(alternate):
                                    freq_sum += freq_2
                            
                        #Now we check if the condition is fullfilled with the new frequency
                        if (lower_bound < freq_sum <= upper_bound) or (top_lower_bound < freq_sum <= top_upper_bound):
                            NT_state_list.append("pass")
                        else:
                            NT_state_list.append("fail")
                        
                    alternate_list_of_NT_state_list.append(NT_state_list)

                max_pass_count = 0
                list_of_pass_count_and_alternate_tupels = []   
                temp_good_positions_list = []
                temp_good_allels_list = []
                temp_freq_list = []
                for alternate, NT_state_list, freq in zip(alternate_list, 
                                                          alternate_list_of_NT_state_list, 
                                                          freq_list):

                    pass_count = Counter(NT_state_list)["pass"]
                    ref_pass_sum = Counter(NT_state_list)["ref"] + Counter(NT_state_list)["pass"]
                    list_of_pass_count_and_alternate_tupels.append((pass_count,
                                                                    alternate,
                                                                    NT_state_list))   
                    '''
                    if position == "921":
                        temp_str = "Test"
                        log_file.write(temp_str + "\n")
                        temp_str = "Run: " + run + " Reference: " + reference
                        log_file.write(temp_str + "\n")
                        temp_str = "Pos: " + str(position) 
                        log_file.write(temp_str + "\n")
                        temp_str = "obs_Freq: " + str(freq_list) + " freq_criteraia: " + str(freq_tupel)
                        log_file.write(temp_str + "\n")
                        temp_str = "from :" + str(alternate_list) + " " + str(alternate_list_of_NT_state_list)
                        log_file.write(temp_str + "\n")
                        temp_str = "REF_pass_sum: " + str(ref_pass_sum)
                        log_file.write(temp_str + "\n")
                        log_file.flush()
                        raise Testing
                '''
                    if max_pass_count < pass_count:
                        max_pass_count = pass_count

                    if ref_pass_sum == len(alternate):
                        temp_good_positions_list.append(position)
                        temp_good_allels_list.append(alternate)
                        temp_freq_list.append(freq)
                        error_count += 1 
                
                #if only one sequence passed, append it. 
                if error_count == 1:                    
                    good_positions_list.append(temp_good_positions_list[0])
                    good_allels_list.append(temp_good_allels_list[0])
                
                #If two alternate sequences passed, check if one fulfills the primary freq criteria, 
                #and only raise an error if both match the primary criteria               
                if error_count > 1:
                    second_error_count = 0
                    for temp_position, temp_alternate, temp_freq in zip(temp_good_positions_list,
                                                                             temp_good_allels_list,
                                                                             temp_freq_list):
                        if (lower_bound < temp_freq <= upper_bound):
                            good_positions_list.append(temp_position)
                            good_allels_list.append(temp_alternate)
                            second_error_count += 1
                        if second_error_count > 1:
                            temp_str = "Error in passing complex polymorphism: two or more Polymorphisms match all criteria"
                            log_file.write(temp_str + "\n")
                            temp_str = "Pos: " + str(position) 
                            log_file.write(temp_str + "\n")
                            temp_str = "obs_Freq: " + str(freq_list) + " freq_criteraia: " + str(freq_tupel)
                            log_file.write(temp_str + "\n")
                            temp_str = "from :" + str(alternate_list) + " " + str(alternate_list_of_NT_state_list)
                            log_file.write(temp_str + "\n")
                            temp_str = "REF: " + str(REF)
                            log_file.write(temp_str + "\n")
                            log_file.flush()
                            raise MulitpleFrequenciesMatchingCriteria
                            
                #If none of the Squences matched the criteria we generate a new sequence consisting 
                #of all non reference NT which passed the condition
                if max_pass_count > 0 and error_count == 0:
                    for pass_count_and_alternate_tupel in list_of_pass_count_and_alternate_tupels:

                        pass_count = pass_count_and_alternate_tupel[0]
                        alternate = pass_count_and_alternate_tupel[1]                       
                        NT_state_list = pass_count_and_alternate_tupel[2]
                        pass_indices = find_duplicate_indices(pass_count_and_alternate_tupel[2],"pass")
                        
                        #Again check if we are dealing with a insertion/deletion reference
                        if len(alternate) != len(REF):
                            if len(alternate) > len(REF):
                                is_ins_del = "ins"
                                index_range = (len(REF),len(alternate))
                            else:
                                is_ins_del = "del"
                                index_range = (len(alternate),len(REF))
                        else: 
                            is_ins_del = "no"
                            index_range = (len(REF),len(alternate))

                        if max_pass_count == pass_count:

                            snp_alternate = ""
                            for index in range(0,index_range[0]):
                                
                                if NT_state_list[index] == "pass":
                                    snp_alternate += alternate[index]
                                else:
                                    snp_alternate += REF[index]
                                    
                            #This for lop only get's triggered if we are dealing with an ins/del
                            for index in range(index_range[0],index_range[1]):
                                if is_ins_del == "del":
                                    if NT_state_list[index] == "pass":
                                        snp_alternate += ""
                                    else:
                                        snp_alternate += REF[index]
                                        
                                if is_ins_del == "ins":                                
                                    if NT_state_list[index] == "pass":
                                        snp_alternate += alternate[index]
                                    else:
                                        snp_alternate += ""
                                    
                                
                            good_positions_list.append(position)
                            good_allels_list.append(snp_alternate)
                            
                            
                            #Part 1
                            #Check if there are two diverging sequences and throw an error
                            #Do not throw an error if all sequences agree in the NT they pass
                            if error_count == 0:
                                check_pass_index_list = pass_indices
                                error_count += 1
                            else:
                                if check_pass_index_list != pass_indices:
                                    error_count += 1



                        if error_count > 1:
                            #Part 2
                            #Check if there are two diverging sequences and throw an error
                            #Do not throw an error if all sequences agree in the NT they pass
                            temp_str = "ERROR = " + "MulitpleFrequenciesMatchingCriteria"
                            log_file.write(temp_str + "\n")
                            temp_str = "Error in new alternate_sequence generation, tupel_list ="
                            log_file.write(temp_str + "\n")
                            log_file.write(temp_str + "\n")
                            temp_str = "freq = " + str(freq) + " from: " + str(freq_list)
                            log_file.write(temp_str + "\n")
                            temp_str = "Boundaries = " + str(freq_tupel) + " and " + str(top_lower_bound) + "-" + str(top_upper_bound)
                            log_file.write(temp_str + "\n")
                            log_file.flush()
                            raise MulitpleFrequenciesMatchingCriteria  
           
                    
            else:
                error_count = 0
                for freq, alternate in zip(freq_list, alternate_list):
                    if (lower_bound < freq <= upper_bound) or (top_lower_bound < freq <= top_upper_bound):
                        good_positions_list.append(position)
                        good_allels_list.append(alternate)
                        error_count += 1
                    if error_count > 1:
                        temp_str = "Error in SNP detection. Multiple Frequencies Matching Criteria"
                        log_file.write(temp_str + "\n")
                        log_file.flush()
                        raise MulitpleFrequenciesMatchingCriteria
            '''
            if position == "921":
                temp_str = "Test"
                log_file.write(temp_str + "\n")
                temp_str = "Run: " + run + " Reference: " + reference
                log_file.write(temp_str + "\n")
                temp_str = "Pos: " + str(position) 
                log_file.write(temp_str + "\n")
                temp_str = "obs_Freq: " + str(freq_list) + " freq_criteraia: " + str(freq_tupel)
                log_file.write(temp_str + "\n")
                temp_str = "from :" + str(alternate_list) + " " + str(alternate_list_of_NT_state_list)
                log_file.write(temp_str + "\n")
                temp_str = "REF: " + str(REF)
                log_file.write(temp_str + "\n")
                log_file.flush()
                raise Testing
            '''    
        positions_list_of_lists.append((good_positions_list, good_allels_list)) 
        
    return positions_list_of_lists
        
def get_pos (line):
    line_tab_split_list = list(line.split("\t"))
    pos = line_tab_split_list[1]
    return pos

def check_line_usable_and_alternates(line, good_position_list, good_alternates_list):
    line_pos = get_pos(line)
    usable = False
    alternate_out = []
    for position, alternate  in zip(good_position_list,good_alternates_list):
        if position == line_pos:
            usable = True
            alternate_out = alternate
    return (usable, alternate_out)

def edit_line(line,alternate):
    line_tab_split_list = list(line.split("\t"))
    line_tab_split_list[4] = alternate
    line_out = "\t".join(line_tab_split_list)
    return line_out

def write_filtered_vcf(position_tuple_list, input_path, output_path):
    old_lines = read_VCF_file_to_lines(input_path)
    good_position_list = position_tuple_list[0]
    good_alternates_list = position_tuple_list[1]
    new_lines = []
    usable_part_of_document = False
    for old_line in old_lines:
        #skip all lines containing a "#" -> only read lines actually containing data
        if usable_part_of_document == False:
            hastags = re.findall("#", old_line)
            if hastags == []:
                usable_part_of_document = True
            else:
                new_lines.append(old_line)
                continue
        usable_alternate_tuple = check_line_usable_and_alternates(old_line, 
                                                                  good_position_list, 
                                                                  good_alternates_list)
        #Check if the line is usable
        if usable_alternate_tuple[0] == True:
            new_line = edit_line(old_line, usable_alternate_tuple[1])
            new_lines.append(new_line)
        else:
            continue  
    
    with open(output_path, 'w') as file:
        for line in new_lines:
            file.write(line)
            
#Check conditions
conditions = sys.argv

for condition in conditions:
    if "--test" == condition or "-t" == condition:
        test = True
    else:
        test = False
    
    if "--cluster" == condition or "-c" == condition:
        cluster = True
    else:
        cluster = False


def run_seperate_strains_filter(candidates_df, bam_dir, skip_list, is_test, log_file):
    #Readout the relevant lines
    runs_list = candidates_df["Run"].tolist()
    references_list = candidates_df["Reference"].tolist()
    freq_list_of_lists_of_tuples = get_freq_list_of_lists_of_tuples(candidates_df)
    vcf_file_name_pattern = "*_freebayes_filtered_N15_C5_continuous.vcf"
    vcf_file_name_str = "_freebayes_filtered_N15_C5_continuous.vcf"

    index = 1
    total_index = len(runs_list)
    for run, reference, freq_list_of_tuples in zip(runs_list, references_list, freq_list_of_lists_of_tuples):
        start_run_time = time.time()
        
        folder_path = os.path.join(bam_dir, run)
        os.chdir(folder_path)

        temp_str = "Starting seperation for Run_Reference: " + str(run) + "_" + str(reference)
        log_file.write(temp_str + "\n")
        log_file.flush()

        #If we are only testing, don't run everything
        if is_test and index > 3:
            index += 1
            continue
        #skip ahead if this run is in the skip index
        if index in skip_list:
            new_line = "Skipped because of skip_list " + str(index) + " out of: " + str(total_index)
            log_file.write(new_line + "\n")
            log_file.flush()
            index += 1
            continue
        
        
        vcf_files= glob.glob(vcf_file_name_pattern)  
        
        for vcf_file in vcf_files:
            reference_search = re.findall(reference, vcf_file)
            if len(reference_search) > 0:
                vcf_file_path = os.path.join(folder_path, vcf_file)
            else:
                vcf_file_path = []
                
            if vcf_file_path != []:
                data_df = turn_lines_into_df(read_VCF_file_to_lines(vcf_file_path))       
                
                good_positions_lis_tup_lis = get_good_positions_list_of_tupel_of_list_and_list(data_df,
                                                                                            freq_list_of_tuples,
                                                                                            log_file)
                for good_positions_tup_lis, freq_tup in zip(good_positions_lis_tup_lis, freq_list_of_tuples):
                    new_vcf_file_name = "_frbys_F" + str(freq_tup[0]) + "_to_" + str(freq_tup[1]) + "_Variant.vcf"
                    vcf_output_file_path = vcf_file_path.replace(vcf_file_name_str,new_vcf_file_name)
                    #write the file 
                    write_filtered_vcf(position_tuple_list = good_positions_tup_lis, 
                                    input_path = vcf_file_path, 
                                    output_path = vcf_output_file_path)
                    
                    
                
                    
        end_run_time = time.time()
        run_time = (end_run_time - start_run_time)
        temp_str = "Done: " + str(run) + "_" + str(reference) +" Time needed:" + str (run_time)
        log_file.write(temp_str + "\n")
        log_file.flush()
        index += 1



#Assign folder paths
Path(os.path.join(args.input, "Logs")).mkdir(parents=True, exist_ok=True)
log_file_path = Path(os.path.join(args.input, "Logs","seperate_strains_vcf_log.txt"))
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
run_seperate_strains_filter(candidates_df, bam_dir, skip_list, args.test, log_file)



end_time = time.time()
time_elapsed = (end_time - start_time)
temp_str = "Total Runtime of Programm =" + str(time_elapsed)
log_file.write(temp_str + "\n")
log_file.flush()
    
