'''
Programm for downloading all bams and references, based on the candidates.xml file.
Required inputs: 
    -i the master directory (BamDir).
        example: -i /home/user/serratus
    -d the download directory of your browser


The webdriver will remain open so as not to cancel any 
'''
#Necessary Imports
#from httplib2 import DigestAuthentication
import requests
import numpy as np
from bs4 import BeautifulSoup
import pandas as pd
import re #for extracting strings in brackets
import pathlib
from pathlib import Path
import time
import openpyxl
import sys
import argparse
import os
import glob
import subprocess

from selenium import webdriver
from selenium.webdriver.common import keys
from selenium.webdriver.edge.options import Options
from selenium.webdriver.support import expected_conditions as EC
from selenium.webdriver.support.ui import WebDriverWait
from selenium.webdriver.common.by import By
from selenium.common.exceptions import NoSuchElementException
from selenium.common.exceptions import StaleElementReferenceException

class Error(Exception):
    """Base class for other exceptions"""
    pass

class InputError(Error):
    def __init___(self,dErrorArguments):
        Exception.__init__(self,"my exception was raised with arguments {0}".format(dErrArguments))
        self.dErrorArguments = dErrorArguements

class DownloadError(Exception):
    """Base class for other exceptions"""
    pass

def dir_path(string):
    if os.path.isdir(string):
        return string
    else:
        raise NotADirectoryError(string)

parser = argparse.ArgumentParser()
parser.add_argument("-i", "--input", 
                    action ="store",
                    type=dir_path ,
                    required=True, 
                    help="Input master Directory also reffered to as BamDir")
parser.add_argument("-d", "--download", 
                    action ="store",
                    type=dir_path ,
                    required=True, 
                    help="Download Directory of your browser")
parser.add_argument("-t", "--timeout", 
                    action ="store",
                    type=int ,
                    default = 600 ,
                    required=False, 
                    help="Set Timeout time in seconds before programm raises an error. default = 10min per downlaod.")

args = parser.parse_args()

def find_duplicate_indices(sequence,item):
    '''
    function will check if a list contains multiple instances of the same
    value, and will return the postitions of those duplicate values. 
    '''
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

def download_bams (candidates_df, download_dir,timeout):
    '''
    Function will download all bam files corresponding to the runs in the candidates_df
    to the download directory of firefox.
    it will return a list of all downloaded runs 
    '''
    Url_base = "https://www.serratus.io/explorer/nt?run="    

    runs = candidates_df["Run"].tolist()
    short_runs_list = []

    #turn run id into the correct download links
    URLs = []
    for i in range(len(runs)):
        URL = Url_base + runs[i] #+".bam"
        short_runs_list.append(runs[i])        
        URLs.append(URL)
        
    #drop all duplicates
    URLs = list(dict.fromkeys(URLs))
    short_runs_list = list(dict.fromkeys(short_runs_list))
    #open all the links and download the data
    driver = webdriver.Firefox()

    download_bam_button_css = "button.bg-gray-100:nth-child(5)"
    
    i = 0
    for URL,run in zip(URLs,short_runs_list):
        
        #Go to the webpage and click on the download button
        driver.get(URL)
        WebDriverWait(driver, 20).until(EC.presence_of_element_located((By.CSS_SELECTOR,download_bam_button_css)))
        driver.find_element_by_css_selector(download_bam_button_css).click()
        
        #give the user 10 seconds to click on the "automatically save all files" button
       
        if i == 0:
            time.sleep(10)
        i += 1   

        #wait until there is no more *run.bam.part file in the download directory = Download has finished
        stop = False
        seconds_counter = 0
        while stop == False :
            time.sleep(1)
            seconds_counter += 1
            os.chdir(download_dir)
            partial_file_pattern = "*" + run + ".bam.part"
            partial_files = glob.glob(partial_file_pattern)

            if len(partial_files) == 0:
                stop = True
            else: 
                time.sleep(2)
                seconds_counter += 2
            if seconds_counter > timeout :
                raise TimeoutError ("Download timed out on link",URL)
    
    driver.quit()
    return short_runs_list

def create_subdirectories (target_dir, run_list):
    '''
    Function to create a seperate subdirectory for each run in the target directory
    '''
    os.chdir(target_dir)
    for new_dir_name in run_list:
        Path(os.path.join(target_dir, new_dir_name)).mkdir(parents=True, exist_ok=True)

def move_bams(target_dir,origin_dir,run_list):
    '''
    Function for moving all downloaded bam files to the newly created directories
    '''

    for run in run_list:
        file_name = run + ".bam"
        original_file_path = Path(os.path.join(origin_dir, file_name))
        target_file_path = Path(os.path.join(target_dir, run, file_name))
        os.replace(original_file_path, target_file_path)

def split_bam_files(target_dir, candidates_df):
    '''
    Funciton will use bamtools to split all bam files into it's parts, each one alligned
    to a different reference.
    '''
    runs_list = candidates_df["Run"].tolist()
    references_list = candidates_df["Reference"].tolist()
    for run, reference in zip(runs_list, references_list):
        file_name = run + ".bam"
        file_path = Path(os.path.join(target_dir, run, file_name)) 
        subprocess.run(["bamtools", "split", "-in",  file_path, "-reference"])

def delete_non_reference_bam_files(target_dir, candidates_df):
    '''
    Function will itterate through all bam files in the subdirectories of the target dir.
    It will delete all which are not the original bam file, and do not correspond to a 
    reference in the candidates df. (All the unnecessary ones)
    '''
    runs_list = candidates_df["Run"].tolist()
    references_list = candidates_df["Reference"].tolist()

    for run, reference in zip(runs_list, references_list):
        
        folder_path = Path(os.path.join(target_dir, run)) 
        os.chdir(folder_path)
        bam_files= glob.glob("*.bam")
        for bam_file in bam_files:
            
            skip_file = False
            original_bam = run + ".bam"
            file_path = Path(os.path.join(folder_path, bam_file))
            
            indices = find_duplicate_indices(runs_list,run)
            
            for index in indices:
                reference_search = re.findall(references_list[index], bam_file)

                #we don't want to delete the bamfiles alligned to our refrences
                if len(reference_search) != 0:
                    skip_file = True
                
            #We don't want to delete the orginial bam file
            if bam_file == original_bam:
                skip_file = True
                
            if skip_file == False:
                os.remove(file_path)       
def index_bam_files (target_dir, candidates_df):
    '''
    Function will iterate through all bam files in all subdirectories and index them
    for use with IGV. 
    '''
    runs_list = candidates_df["Run"].tolist()
    references_list = candidates_df["Reference"].tolist()
    for run, reference in zip(runs_list, references_list):
        folder_path = Path(os.path.join(target_dir, run))  
        os.chdir(folder_path)
        bam_files= glob.glob("*.bam")
        
        for bam_file in bam_files:
            reference_search = re.findall(reference, bam_file)
            if len(reference_search) > 0:
                    file_path = Path(os.path.join(folder_path, bam_file))
                    subprocess.run(["samtools", "index", file_path])

def download_References_and_annotations(target_dir, candidates_df):
    '''
    Function will download all refrence.fasta and reference.gff files from the
    NCBI database. 
    '''
    runs_list = candidates_df["Run"].tolist()
    references_list = candidates_df["Reference"].tolist()
    for run, reference in zip(runs_list, references_list):
        folder_path = Path(os.path.join(target_dir, run))
        os.chdir(folder_path)    
    
        #download fasta and gff3 from ncbi
        subprocess.Popen(["ncbi-acc-download", "--format", "fasta", reference])
        time.sleep(5) #sleep time required so that ncbi doesn't kick us out
        subprocess.Popen(["ncbi-acc-download", "--format", "gff3", reference])
        time.sleep(5) #sleep time required so that ncbi doesn't kick us out




candidates_path = os.path.join(args.input, "Results", "candidates.xlsx")
candidates_df = pd.DataFrame(pd.read_excel(candidates_path, engine='openpyxl'))
candidates_df = candidates_df[candidates_df['Run'].notna()]

print("Downloading ",len(list(dict.fromkeys(candidates_df["Run"].tolist()))), " Bam Files") 
downloaded_runs_list = download_bams(candidates_df, args.download, args.timeout)
print("Done Downloading ",len(downloaded_runs_list)," Bam Files")

print("Moving Bam files to subdirecories")
create_subdirectories(args.input, downloaded_runs_list)
move_bams(args.input, args.download, downloaded_runs_list) 
print("Done moving Bam files")

print("Splitting and indexing Bam files")
split_bam_files(args.input, candidates_df)
delete_non_reference_bam_files(args.input, candidates_df)
index_bam_files (args.input, candidates_df)
print("Done splitting and indexing Bam Files")

minutes_needed = round(len(candidates_df["Run"].tolist()) * 10 / 60)
print("Downloading Refrences and Annotations. This will take at least ",
minutes_needed, " minutes due to NCBI download limits")
download_References_and_annotations(args.input, candidates_df)
print("done")
