#!/usr/bin/python3
# ===============================================================
# date       : 12 mars 2022 
# author     : fmv
# decription : convert POSFF (mdff) to XYZ 
# ===============================================================
import sys
import datetime
import argparse
from config import Config
from config import Ion

def main_parser():

    parser = argparse.ArgumentParser(description='')
    parser.add_argument('-i','--input', help='Input file name',required=True,dest="input_file")
    parser.add_argument('-o','--output',help='Output file name',required=True,dest="output_file")
    parser.add_argument('-s','--scale',help='scaling ',type=float, required=False,dest="scale",default=1.0)
    args = parser.parse_args()

    return args


if __name__ == "__main__":

    separator=60*"="
    now = datetime.datetime.now()
    print(separator)
    print(now.strftime("%Y-%m-%d %H:%M"))
    print("author : filipe.manuel.vasconcelos@gmail.com")
    print(separator)
    print("Running fftoxyz ...")
    print("This script generate xzy file from POSFF file")
    args = main_parser()

    input_file=args.input_file
    output_file=args.output_file
    scale=args.scale

    ions=[]
    conf_pos=Config(ions=ions)
    conf_pos.read_POSFF(input_file)
    conf_pos.write_XYZ(output_file,scale=scale)
    print("file "+output_file+" generated")

