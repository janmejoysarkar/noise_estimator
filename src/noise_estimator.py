#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Mon Jun 29 11:52:45 AM CEST 2026
@author: sarkar
@hostname: SARJA-TL26

DESCRIPTION
Calculate the noise of an image array.
Currently prepared for 4k images only.
To be implemented for SUIT RoI and segments.
"""
import numpy as np
import os
from sunpy.map import Map
import matplotlib.pyplot as plt

def dn_to_pe(img_arr):
    """
    DESCRIPTION:
    Converts full 4k SUIT images from DN to photoelectrons (pe-)
    INPUT:
    Image array in DN
    RETURNS:
    2D np array in pe-
    """
    gain_matrix= np.ones(shape=(4096,4096))
    gain_matrix[:2048, :2048]*=gain_E
    gain_matrix[2048:, :2048]*=gain_F
    gain_matrix[2048:, 2048:]*=gain_G
    gain_matrix[:2048, 2048:]*=gain_H
    return img_arr*gain_matrix

def noise_calc(pe):
    """
    DESCRIPTION: 
    Calculates noise per pixel. Vectorized for array-like inputs.
    Returns array when array is entered.
    INPUT: Photoelectron value (or pe- array)
    RETURNS: pe- noise (or pe- noise array)
    """
    shot_noise= np.sqrt(pe)
    read_noise= np.sqrt(READ_SIG)
    dark_noise= np.sqrt(dark)
    scatter_res= pe*SCATTER_PC[ftr_name]/100
    prnu_res= pe*PRNU_PC[ftr_name]/100
    noise= np.sqrt(shot_noise**2+
                   read_noise**2+
                   dark_noise**2+
                   scatter_res**2+
                   prnu_res**2)#pe-
    return noise


if __name__=='__main__':
    # Constants
    READ_TIME= 18 #sec. Read time for 4k image
    READ_SIG= 9 #e-
    PRNU_PC= {"NB01":0.43,"NB02":0.43,"NB03":0.43,
              "NB04":0.43,"NB05":0.43,"NB06":0.33,
              "NB07":0.33,"NB08":0.33,"BB01":0.33,
              "BB02":0.33,"BB03":0.33} #PRNU percentages
    SCATTER_PC= {"NB01":0.4,"NB02":0.3225,"NB03":1.0275,
                 "NB04":0.655,"NB05":0.3625,"NB06":0.17725,
                 "NB07":0.505,"NB08":1.67,"BB01":0.5875,
                 "BB02":0.2175,"BB03":0.9025} #scatter percentages
    # paths
    proj_path= os.path.abspath('..')
    # image attributes
    file= os.path.join(proj_path, 'data/SUT_C26_0073_001996_Lev1.0_2026-03-29T03.25.29.855_00F1NB04.fits')
    m= Map(file)
    image_dn= m.data
    ftr_name=m.meta['FTR_NAME']
    exp= m.meta['CMD_EXPT']/1000
    gain_E= float(m.meta['AMP_G_E'])
    gain_F= float(m.meta['AMP_G_F'])
    gain_G= float(m.meta['AMP_G_G'])
    gain_H= float(m.meta['AMP_G_H'])
    dark= 1.82*(exp+READ_TIME) # sec. Read time for 4k image
    # analysis
    image= dn_to_pe(image_dn) #convert to pe-
    mask= image>=0
    filt_image= image*mask # Taking 0 and positive vals for analysis
    noise_arr= noise_calc(filt_image) #pixel-wise noise in pe-
    total_noise= np.sqrt(np.sum(np.square(noise_arr))) # Total noise of the array
    print(total_noise, 'e-')
    # plot- Change limits manually
    fig, ax= plt.subplots(1,2,sharex= True, sharey=True)
    ax[0].imshow(noise_arr, vmax=500, origin='lower')
    ax[0].set_title("Noise (e-)")
    ax[1].imshow(filt_image, vmax= 4.5e4, origin='lower')
    ax[0].set_title("Image (e-)")
    plt.show()
