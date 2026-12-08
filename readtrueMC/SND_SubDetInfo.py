'''information about position of SND subdetectors, to be used in the analysis of the hits in the SND'''

import os
import sys

def finish(status=0):
    """Flush and exit without PyROOT teardown (see _alive)."""
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(status)

def get_Si_X_number(hit_z, Si_Zmin, Si_pitch, Timing0_Z, Timing1_Z, Timing_dZ):
    """among the HGC stations, which one does the hit belong to"""
    if hit_z > Timing1_Z:
        ztimingoffset = Timing_dZ * 2
    elif hit_z > Timing0_Z:
        ztimingoffset = Timing_dZ
    else:
        ztimingoffset = 0
    return int((hit_z - Si_Zmin - ztimingoffset) / Si_pitch)

def get_SiPad_number(hit_z, SiPad_Zmin, SiPad_pitch):
    """among the MGC SiPads, which one does the hit belong to"""
    return int((hit_z - SiPad_Zmin) / SiPad_pitch)

def get_MTC_Station_number(hit_z, MTC_Zmin, MTC_pitch):
    """among the MTC stations, which one does the hit belong to"""
    return int((hit_z - MTC_Zmin) / MTC_pitch)

def get_subdetID(hit_detectorID, hit_z, SD_config):
    if (hit_detectorID == int(SD_config["MTC"]["DetID"])):
        MTC_config = SD_config["MTC"]
        return get_MTC_Station_number(hit_z, float(MTC_config["MTC_Zmin"]),float(MTC_config["MTC_pitch"])), "MTC"
    elif (hit_detectorID == int(SD_config["MGC"]["DetID"])):
        MGC_config = SD_config["MGC"]
        return get_SiPad_number(hit_z,float(MGC_config["SiPad_Zmin"]),float(MGC_config["SiPad_pitch"])), "MGC"
    elif (hit_detectorID == int(SD_config["HGC"]["DetID"])):
        HGC_config = SD_config["HGC"]
        return get_Si_X_number(hit_z,
                               float(HGC_config["Si_Zmin"]),float(HGC_config["Si_pitch"]),
                               float(HGC_config["Timing0_Z"]),float(HGC_config["Timing1_Z"]),float(HGC_config["Timing_dZ"])
                               ), "HGC"
    else:
        print("No Valid Detector Number {}! Please check".format(hit_detectorID))
        finish(-1)
        return -1, "Unknown" #should not be reached anyway
    

    
    