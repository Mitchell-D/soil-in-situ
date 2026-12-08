import numpy as np
import zarr
from pathlib import Path
from datetime import datetime,timedelta
from multiprocessing import Pool

def mp_get_station_samples(args):
    return args,get_station_samples(**args)

def get_station_samples(
        zarr_store_src, zarr_store_out, network_key, station_key, sample_set,
        hours_per_sample, min_soil_sensors=2, min_soil_obs_per_sensor=6,
        min_hour_precip=None, min_num_samples=8,
        ):
    """ """
    zarr_path = f"/{network_key}/{station_key}"
    zstn = zarr.open(zarr_store_src, path=zarr_path, mode="r")

    ## only keep precip and soil moisture above 1m depth
    depths = [
        zstn.attrs["sensor_depths"][vk]
        for vk in zstn.attrs["labels"]
        ]
    vixs,vlabels = zip(*[
        (vix,"_".join((vk,lk,nk)))
        for vix,(vk,lk,nk) in enumerate(map(
            lambda v:v.split("_"),
            zstn.attrs["labels"]
            ))
        if vk in ["prcp", "soilm"]
        and max(depths[vix]) <= 1
        ])

    ## make sure precip is present
    if "prcp_0_0" not in vlabels:
        print(f"Ignoring station with no precip: {zarr_path}")
        return None
    if len(set(list(zip(*map(
            lambda v:v.split("_"),
            [vk for vk in vlabels if vk.split("_")[0] == "soilm"]
            )))[1])) < min_soil_sensors:
        print(f"Ignoring station with too few soil sensors: {zarr_path}")
        return None

    vix_precip = vlabels.index("prcp_0_0")

    ## leading residual ignored to enable equal-sized segments
    hps = hours_per_sample
    rsd = zstn["data"].shape[0] % hps

    ## reshape to uniform size samples
    data = zstn["data"][rsd:][:,vixs].reshape(-1, hps, len(vixs))
    flags = zstn["flags"][rsd:][:,vixs,0].reshape(-1, hps, len(vixs))
    times = zstn["times"][rsd:].reshape(-1, hps)

    ## ignore data not marked as good
    data[flags != "G"] = np.nan

    ## ignore samples with any NaN precip
    m_hasp = ~np.any(np.isnan(data[:,:,vix_precip]), axis=1)
    data = data[m_hasp]
    times = times[m_hasp]

    if not min_hour_precip is None:
        m_prcp = np.any(
            data[:,:,vix_precip] >= min_hour_precip,
            axis=1
            )
        data = data[m_prcp]
        times = times[m_prcp]

    ## a depth layer is valid if one of the sensors at that depth have a number
    ## of non-NaN observations exceeding min_soil_obs_per_sensor
    vix_soilm,vk_soilm = zip(*[
        (vix,vk) for vix,vk in enumerate(vlabels)
        if vk.split("_")[0] == "soilm"
        ])
    soilm_by_depth = {}
    for vix,vk in zip(vix_soilm, vk_soilm):
        d = float(np.average(zstn.attrs["sensor_depths"][vk]))
        if d not in soilm_by_depth.keys():
            soilm_by_depth[d] = []
        soilm_by_depth[d].append(data[:,:,vix])
    valid_nobs_by_depth = []
    for dk,sm in soilm_by_depth.items():
        sm = np.stack(sm, axis=0)
        nobs = np.count_nonzero(np.isfinite(sm), axis=2)
        m_nobs = np.any(nobs > min_soil_obs_per_sensor, axis=0)
        valid_nobs_by_depth.append(m_nobs.astype(int))
    m_valid_nobs = np.sum(valid_nobs_by_depth, axis=0) > min_soil_sensors
    data = data[m_valid_nobs]
    times = times[m_valid_nobs]

    if times.shape[0] < min_num_samples:
        return None

    zout = zarr.open(zarr_store_out, path=sample_set, mode="a")
    skey = "_".join((network_key, station_key))
    if skey in zout.keys():
        del zout[skey]
    zout.create_group(skey)
    zout[skey].attrs.update({
        **zstn.attrs,
        "labels":vlabels,
        "sensor_depths":{
            vk:float(np.average(zstn.attrs["sensor_depths"][vk]))
            for vk in vlabels
            },
        })
    zout[skey].create_array("times", data=times)
    zout[skey].create_array("data", data=data)
    return data.shape

if __name__=="__main__":
    zarr_src_path = Path("data/ismn_19900101_20261202.zarr")
    zarr_out_path = Path("data/ismn-samples.zarr")

    extract_networks = [
        "ARM",
        "SCAN",
        "USCRN",
        ]

    exclude_stations = [
        "BeasleyLake",
        ]

    lat_range = (24.607, 39.478)
    lon_range = (-94.148, -73.233)

    sample_set = "samples-southeast-17h-0"
    sample_notes = "ignoring samples with any NaN precip, less than 2 soil" + \
        " moisture sensors above 100cm, and bypassing any soil moisture " + \
        "sensors below 100cm. Samples also must have >2mm precip in one hour"
    #hours_per_sample = 79
    hours_per_sample = 17
    ## minimum number of soil sensors that must be active at different depths
    min_soil_sensors = 2
    ## minimum number of observations that must be acquired per depth
    min_soil_obs_per_sensor = 8
    ## minimum number of allowable samples to return for a station
    min_num_samples = 8
    ## samples must have at least one hour with this much precip (mm)
    #min_hour_precip = None
    min_hour_precip = 2

    nworkers = 6

    """ ------------( end normal configuration )------------ """

    zgrp_src = zarr.open(zarr_src_path, mode="r")

    args = []
    for nk in zgrp_src.keys():
        if not extract_networks is None and not nk in extract_networks:
            continue
        for sk in zgrp_src[nk].keys():
            if not exclude_stations is None and sk in exclude_stations:
                continue
            ## ignore stations outside spatial bounds
            coords = zgrp_src[nk][sk].attrs["latlon"]
            if not lat_range is None:
                if not (lat_range[0] <= coords[0] <= lat_range[1]):
                    continue
            if not lon_range is None:
                if not (lon_range[0] <= coords[1] <= lon_range[1]):
                    continue
            args.append({
                "zarr_store_src":zarr_src_path,
                "zarr_store_out":zarr_out_path,
                "network_key":nk,
                "station_key":sk,
                "sample_set":sample_set,
                "hours_per_sample":hours_per_sample,
                "min_soil_sensors":min_soil_sensors,
                "min_soil_obs_per_sensor":min_soil_obs_per_sensor,
                "min_num_samples":min_num_samples,
                "min_hour_precip":min_hour_precip,
                })

    zgrp_out = zarr.open(zarr_out_path, mode="a")
    if sample_set in zgrp_out.keys():
        raise ValueError(f"Sample set {sample_set} already exists")
    zgrp_out.create_group(sample_set)
    zgrp_out[sample_set].attrs.update({
        "sample_notes":sample_notes,
        "lat_range":lat_range,
        "lon_range":lon_range,
        "hours_per_sample":53,
        "exclude_stations":exclude_stations,
        "extract_networks":extract_networks,
        "min_soil_sensors":min_soil_sensors,
        "min_soil_obs_per_sensor":min_soil_obs_per_sensor,
        "min_num_samples":min_num_samples,
        "min_hour_precip":min_hour_precip,
        })

    with Pool(nworkers) as pool:
        for a,r in pool.imap_unordered(mp_get_station_samples, args):
            print(f"Finished {a['network_key']} {a['station_key']}", r)
