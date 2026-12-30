# Simple CA simulator in Python
#
# *** Turing Pattern Formation ***
#
# Copyright 2008-2012 Hiroki Sayama
# sayama@binghamton.edu

import matplotlib
matplotlib.use('TkAgg')
from matplotlib.pyplot import figure
import matplotlib.pyplot as plt

import pylab as PL
import random as RD
import scipy as SP
import numpy as np
import argparse
import os
import cv2
import glob

# python LogCATuringPattern_param.py --model 'TuringP4' --iter 30 --dist 'u' --prob 0.5 --Ra1 1 --Ri1 2 --Wa1 0.0 --Wi1 0.0 --Ra2 5 --Ri2 6 --Wa2 1 --Wi2 1 --dsteps 10 --lb 0.85
def main(model):
    es=0.1
    be=2
    en=6

    for du in np.arange(be,en,es):
        for dv in np.arange(be,en,es):
            Du = 10**(-du)
            Dv = 10**(-dv)
            print(Du,Dv)

            if not os.path.exists('Param_PDE'+model+'/'+model+'_'+str(abs(round(math.log10(Du),2))).replace(".","")+'_'+str(abs(round(math.log10(Dv),2))).replace(".","")+"/images"):
                os.makedirs('Param_PDE'+model+'/'+model+'_'+str(abs(round(math.log10(Du),2))).replace(".","")+'_'+str(abs(round(math.log10(Dv),2))).replace(".","")+"/images")
            if not os.path.exists('Param_PDE'+model+'/'+model+'_'+str(abs(round(math.log10(Du),2))).replace(".","")+'_'+str(abs(round(math.log10(Dv),2))).replace(".","")+"/states"):
                os.makedirs('Param_PDE'+model+'/'+model+'_'+str(abs(round(math.log10(Du),2))).replace(".","")+'_'+str(abs(round(math.log10(Dv),2))).replace(".","")+"/states")

# python LogCATuringPattern_param.py --model 'TuringP2' --iter 30 --dist 'u' --prob 0.5 --Ra1 1 --Ri1 2 --Wa1 0.0 --Wi1 0.0 --Ra2 5 --Ri2 6 --Wa2 1 --Wi2 1 --dsteps 10 --lb 0.85
if __name__ == '__main__':
    parser = argparse.ArgumentParser(add_help=True)
    parser.add_argument('--model', type=str, action='store', default=100, dest='model')
    
    args = parser.parse_args()

    main(args.model)
