import math
import numpy as np
import pandas as pd
import re #for extracting strings in brackets
import pathlib
from pathlib import Path
import time
import os
from matplotlib import pyplot as plt
import subprocess
import glob
from collections import Counter
import argparse
import datetime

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
    """Raised when multiple Frequencies match the given criteria
    -> This should never happen"""
    pass

class IndexOutOfRange(Error):
    """Raised when the the index is out of range, which should never happen,
    unless the programm incorrectly handels insertions and deletions"""
    pass
class Testing(Error):
    """Raised when testing"""
    pass
class InputError(Error):
    """Raised by faulty user input"""
    pass

def dir_path(string):
    '''Function to check if the input is actually an existing directory'''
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
args = parser.parse_args()

#defining functions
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
    '''
    Takes lines from a freebayes vcf file, and converts them into a 
    pandas dataframe. 
    All values from the vcf file have their won column in this dataframe.     
    returns the datframe
    '''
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

def make_frequency_barplot (dataframe,run,reference,filter_str, histogramm_file_path):
    '''
    make a histogramm and save it in the histogramm_file_path location. 
    the Histogramm plots mutation frequencies. 
    '''
    AO_list = dataframe["AO"].tolist() # Alternate Observations
    RO_list = dataframe["RO"].tolist() # Refrence Observations
    
    RO_list = [float(x) for x in RO_list]
    frequency_list = []
    for AO,RO in zip(AO_list,RO_list):
        AO_values_list = AO.split(",")
        AO_values_list = [float(x) for x in AO_values_list]
        total_obs = sum(AO_values_list) + RO
        
        for i in range(len(AO_values_list)):
            frequency = AO_values_list[i]/total_obs
            frequency_list.append(frequency)
    
    title_str = " ".join(["freq_hist",run,reference,filter_str])
    bins = np.arange(0, 1.5, 2/100) # fixed bin size

    plt.xlim([0, 1.02])

    plt.hist(frequency_list, bins=bins, alpha=0.8)
    plt.title(title_str)
    plt.xlabel('frequency (bin size = 2%)')
    plt.ylabel('# of mutations occuring at frequency')

    plt.savefig(histogramm_file_path)
    plt.close()
    #return(frequency_list)  

def make_all_histogramms (candidates_df, bam_dir, is_test):
    runs_list = candidates_df["Run"].tolist()
    references_list = candidates_df["Reference"].tolist()
    vcf_file_name_pattern = "*_freebayes_filtered_N15_C5_continuous.vcf"
    filter_str = "filter:_N15_C5_continuous"
    index = 1
    for run, reference in zip(runs_list, references_list):

        if is_test and index > 3:
            index += 1
            continue

        folder_path = os.path.join(bam_dir,run) 
        os.chdir(folder_path) 
        vcf_files= glob.glob(vcf_file_name_pattern)  
        
        for vcf_file in vcf_files:
            reference_search = re.findall(reference, vcf_file)
            if len(reference_search) > 0:
                vcf_file_path = os.path.join(folder_path,vcf_file)
            else:
                vcf_file_path = []
                
            if vcf_file_path != []:
                histogramm_file = vcf_file.replace(".vcf","_hist.png")
                histogramm_file_path = os.path.join(bam_dir, "Frequency_Histogramms", histogramm_file)
                data_df = turn_lines_into_df(read_VCF_file_to_lines(vcf_file_path))
                make_frequency_barplot (data_df,run,reference,filter_str,histogramm_file_path)


def get_frequency_distribution (dataframe, num_strains):
    '''
    Function checks a vcf_df for every postion where different N (=num_strains) virus strains
    have different mutations.
    It then calculates for these mutations: 
    ["Name","Min","Mean","Max","List","Observations"]
    and returns a dataframe containing these informations. 
    '''
    AO_list = dataframe["AO"].tolist() # Alternate Observations
    RO_list = dataframe["RO"].tolist() # Refrence Observations
    RO_list = [float(x) for x in RO_list]
    strain_frequencies = []
    for i in range(num_strains):
        strain_frequencies.append([])
    for AO,RO in zip(AO_list,RO_list):
        AO_values_list = AO.split(",")
        AO_values_list = [float(x) for x in AO_values_list]
        
        #skip if not all strains are observed in this polymorphism
        if len(AO_values_list) != num_strains:
            continue
            
        total_obs = sum(AO_values_list) + RO
        
        frequency_list = []
        for i in range(num_strains):
            frequency = AO_values_list[i]/total_obs
            frequency_list.append(frequency)
        frequency_list.sort()   
        for i in range(num_strains):
            strain_frequencies[i].append(frequency_list[i])
    
    build_dict_list = ["Name","Min","Mean","Max","List","Observations"]
    dictionary = {}
    for element in build_dict_list:
        dictionary[element] = []
        
    for i in range(num_strains):
        name = "Strain_" + str(i+1)
        
        #Sometimes no frequencies are found for a certain number of strains.
        #This if else clause get's around the value error, max([]) would cause. 
        if len(strain_frequencies[i]) != 0:
            dictionary.update(extend_list_in_dict(dictionary, "Name", name))
            dictionary.update(extend_list_in_dict(dictionary, "Min", min(strain_frequencies[i])))
            dictionary.update(extend_list_in_dict(dictionary, "Mean", np.mean(strain_frequencies[i])))
            dictionary.update(extend_list_in_dict(dictionary, "Max", max(strain_frequencies[i])))
            strain_frequencies[i] = [str(x) for x in strain_frequencies[i]]
            dictionary.update(extend_list_in_dict(dictionary, "List", ",".join(strain_frequencies[i])))
            dictionary.update(extend_list_in_dict(dictionary, "Observations", len(strain_frequencies[i])))
        else:
            dictionary.update(extend_list_in_dict(dictionary, "Name", name))
            dictionary.update(extend_list_in_dict(dictionary, "Min", np.nan))
            dictionary.update(extend_list_in_dict(dictionary, "Mean", np.nan))
            dictionary.update(extend_list_in_dict(dictionary, "Max", np.nan))
            dictionary.update(extend_list_in_dict(dictionary, "List", np.nan))
            dictionary.update(extend_list_in_dict(dictionary, "Observations", 0))
    
    df = pd.DataFrame(dictionary)    
    return df         

def get_percentage_conserved (vcf_file_path, conserved_limit = 0.9):
    '''
    calculate the percentage of mutations which lie in the top10 quantil.
    -> The mutations which all Strains have in common = conserved mutations.
    
    Returns: A tupel containing:
    (percent_conserved,len(frequency_list),len(conserved_list),conserved_list,frequency_list)
    '''
    raw_df = turn_lines_into_df(read_VCF_file_to_lines(vcf_file_path))
    
    AO_list = raw_df["AO"].tolist() # Alternate Observations
    RO_list = raw_df["RO"].tolist() # Refrence Observations
    
    RO_list = [float(x) for x in RO_list]
    frequency_list = []
    for AO,RO in zip(AO_list,RO_list):
        AO_values_list = AO.split(",")
        AO_values_list = [float(x) for x in AO_values_list]
        total_obs = sum(AO_values_list) + RO
        
        for i in range(len(AO_values_list)):
            frequency = AO_values_list[i]/total_obs
            frequency_list.append(frequency)
    
    
    conserved_list = [x for x in frequency_list if x > conserved_limit]
    #If clause to avoid division by 0 if there are no mutations.
    if len(frequency_list) == 0:
        percent_conserved = 0
    else:
        percent_conserved = len(conserved_list)/len(frequency_list)*100
    return (percent_conserved,len(frequency_list),len(conserved_list),conserved_list,frequency_list)

def analyze_frequencies (num_strains, vcf_file_path):
    
    raw_df = turn_lines_into_df(read_VCF_file_to_lines(vcf_file_path))
    result_df = get_frequency_distribution(raw_df, num_strains)
            
    return result_df

#Run the analyzer for all frequencies.
def analyze_all_frequencies(candidates_df,bam_dir,                            
                            vcf_file_name_pattern = "*_freebayes_filtered_N15_C5_continuous.vcf"):
    '''
    This Function creates a spreadsheet for each run-reference combination in the corresponding
    subdirectory. 
    It also contains a combined spreadsheet in the Results subdirectory, containing all the
    other spreadsheets in one place.
    These spreadsheets contain information about every postion where different virus strains
    have different mutations. The Function first assumes only 1 Strain, and then increases
    this number up to 5.   
    '''  
    runs_list = candidates_df["Run"].tolist()
    references_list = candidates_df["Reference"].tolist()
    Path(os.path.join(bam_dir, "Results")).mkdir(parents=True, exist_ok=True)
    output_path = os.path.join(bam_dir, "Results", "candidates_frequencies.xlsx")
    #start the writer
    writer = pd.ExcelWriter(output_path, engine='openpyxl')
    for run, reference in zip(runs_list, references_list):
        folder_path = os.path.join(bam_dir, run) 
        os.chdir(folder_path) 
        vcf_files= glob.glob(vcf_file_name_pattern)  
        
        #check all vcf files for our pattern
        for vcf_file in vcf_files:
            reference_search = re.findall(reference, vcf_file)
            if len(reference_search) > 0:
                vcf_file_path = os.path.join(folder_path, vcf_file)
                excel_file = vcf_file.replace(".vcf","") + "_freq_analysis.xlsx"
                excel_file_path = os.path.join(folder_path, excel_file)
            else:
                vcf_file_path = []
            if vcf_file_path != []:
                #go through all strain frequencies from 1 to 5
                for num_strains in range(1,6):
                    conserved_percent = get_percentage_conserved(vcf_file_path = vcf_file_path)[0]
                    
                    number_of_strains_string = "# " + str(num_strains) + "= Number of strains" 
                    conserved_percent_string ="# " + str(conserved_percent) + "%" + "Conserved" 
                    header_df = pd.DataFrame({"Name":[number_of_strains_string],
                                                "Min":[conserved_percent_string],    
                                                "Mean":["#"],
                                                "Max":["#"],
                                                "Observations":["#"]})
                    #Generate new df if first time, add to it if not
                    if num_strains == 1:
                        Run_df = header_df
                    else: 
                        Run_df = pd.concat([Run_df, header_df])
                        
                    
                    frequency_df = analyze_frequencies(num_strains = num_strains,
                                                            vcf_file_path = vcf_file_path)
                    Run_df = pd.concat([Run_df,frequency_df])
                    
                Run_df.to_excel(excel_file_path)
                sheet_name = run + "_" + reference
                Run_df.to_excel(writer, sheet_name=sheet_name)
    writer.save()
    
def update_candidates_df (dataframe,bam_dir,
                          vcf_file_name_pattern = "*_freebayes_filtered_N15_C5_continuous.vcf"):
    '''
    Update the candidates spreadsheet with information about the number of mutations
    and how many of them are in the top 10 percent frequency wise.    
    '''                      
    runs_list = dataframe["Run"].tolist()
    references_list = dataframe["Reference"].tolist()
    
    future_df_dict = {}
    for column in dataframe:
        future_df_dict[column] = dataframe[column].tolist()
        
    percentage_conserved_list =[]
    number_of_mutations_list = []
    conserved_mutations_list = []
    
        
    for run, reference in zip(runs_list, references_list):
        folder_path = os.path.join(bam_dir, run) 
        os.chdir(folder_path) 
        vcf_files= glob.glob(vcf_file_name_pattern)  
        
        #check all vcf files for our pattern
        for vcf_file in vcf_files:
            reference_search = re.findall(reference, vcf_file)
            if len(reference_search) > 0:
                vcf_file_path = os.path.join(folder_path, vcf_file)
            else:
                vcf_file_path = []
            if vcf_file_path != []:
                tup = get_percentage_conserved(vcf_file_path = vcf_file_path)
                
                percentage_conserved_list.append(tup[0])
                number_of_mutations_list.append(tup[1])
                conserved_mutations_list.append(tup[2])
    future_df_dict["%_top10_quantil"] = percentage_conserved_list
    future_df_dict["num_of_muts"] = number_of_mutations_list
    future_df_dict["num_top10_quantil_muts"] = conserved_mutations_list
    
    df = pd.DataFrame(future_df_dict)    
    return df

#Run all the functions
bam_dir = Path(args.input)
candidates_path = os.path.join(args.input, "Results", "candidates.xlsx")
candidates_df = pd.DataFrame(pd.read_excel(candidates_path, engine='openpyxl'))
candidates_df = candidates_df[candidates_df['Run'].notna()]
Path(os.path.join(args.input, "Frequency_Histogramms")).mkdir(parents=True, exist_ok=True)
make_all_histogramms(candidates_df, bam_dir, args.test)
#drop the unnamed: 0 column which pandas introduces every time by reading in the 
#index column
candidates_df.drop('Unnamed: 0', inplace=True, axis=1)
update_candidates_df(candidates_df, bam_dir).to_excel(candidates_path)