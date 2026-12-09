import numpy as np
import zarr
from pathlib import Path
from datetime import datetime,timedelta
from multiprocessing import Pool

from hourly_sample_cleanup import process_precipitation_sample
from hourly_sample_cleanup import find_precipitation_peaks

def mp_get_station_samples(args):
    return args,get_station_samples(**args)

def get_station_samples(
        zarr_store_src, zarr_store_out, network_key, station_key, sample_set,
        precip_key="prcp_0_0",
        other_forcings_keys=[],
        sensor_variables=["soilm"],
        peak_radius=8,
        radius_nan_threshold=.5,
        min_num_depths=2,
        allow_precip_flags=["G"],
        allow_sensor_flags=["G", "S"],
        overwrite=False,
        ):
    """ """
    zarr_path = f"/{network_key}/{station_key}"
    zstn = zarr.open(zarr_store_src, path=zarr_path, mode="a")

    ## make sure precip is present
    if precip_key not in zstn.attrs["labels"]:
        print(f"Ignoring station with no precip: {zarr_path}")
        return None

    ## make sure the sstation has enough distinct depths
    if len(set(list(zip(*map(
            lambda v:v.split("_"),
            [
                vk for vk in zstn.attrs["labels"]
                if vk.split("_")[0] in sensor_variables
                ]
            )))[1])) < min_num_depths:
        print(f"Ignoring station with too few soil sensors: {zarr_path}")
        return None

    ## check the validity of other forcing keys
    for vk in other_forcings_keys:
        if vk not in zstn.attrs["labels"]:
            print(f"forcing {vk} not in {zarr_path}; skipping.")
            return None
        var_id,_,_ = vk.split("_")
        assert var_id not in ["prcp", *sensor_variables], \
            "additional forcings can't be precipitation or a sensor variable"

    ## create a group in the zarr tree for this sample set.
    if "samples" not in zstn.keys():
        zstn.create_group("samples")
    if sample_set in zstn["samples"].keys():
        if overwrite:
            del zstn["samples"][sample_set]
        else:
            print(
                "skipping station with existing sample set",
                network_key, station_key, sample_set,
                )
            return None

    zsamp = zstn["samples"].create_group(sample_set)

    ## extract sensor, forcing, and precip data, as well as time
    ## only keep precip and soil moisture above 1m depth
    depths = [
        zstn.attrs["sensor_depths"][vk]
        for vk in zstn.attrs["labels"]
        ]
    vixs_sensors,labels_sensors = zip(*[
        (vix,"_".join((vk,lk,nk)))
        for vix,(vk,lk,nk) in enumerate(map(
            lambda v:v.split("_"),
            zstn.attrs["labels"]
            ))
        if vk in sensor_variables
        and max(depths[vix]) <= 1
        ])
    sensors = zstn["data"][...][:,vixs_sensors]
    flags_sensors = zstn["flags"][...][:,vixs_sensors,0]

    vixs_forcings = [
        zstn.attrs["labels"].index(vk)
        for vk in other_forcings_keys
        ]
    labels_forcings = other_forcings_keys
    forcings = zstn["data"][...][:,vixs_forcings]
    flags_forcings = zstn["flags"][...][:,vixs_forcings,0]

    vix_precip = zstn.attrs["labels"].index(precip_key)
    precip = zstn["data"][...][:,vix_precip]
    flags_precip = zstn["flags"][...][:,vix_precip,0]

    times = zstn["times"][...]

    ## apply flagging rules to precipitation
    m_pflag = np.full(precip.size, False)
    for apf in allow_precip_flags:
        m_pflag |= (flags_precip == apf)
    precip[~m_pflag] = np.nan

    ## arrange sensor values by depth and sensor key, and apply masking rules
    soilm_by_depth = {}
    for vix,vk in enumerate(labels_sensors):
        d = float(np.average(zstn.attrs["sensor_depths"][vk]))
        if d not in soilm_by_depth.keys():
            soilm_by_depth[d] = {}
        sdata = sensors[:,vix]

        ## apply masking rules by the flags allowed
        m_sflag = np.full(sdata.size, False)
        for asf in allow_sensor_flags:
            m_sflag |= (flags_sensors[:,vix] == asf)
        sdata[~m_sflag] = np.nan

        soilm_by_depth[d][vk] = sdata

    ## m_precip is True where there is nonzero precip within peak_radius
    ## hours of any given timestep. This guarantees there is a buffer of
    ## no-rain hours before and after each identified sample.
    m_precip = 0 < np.nansum(
        np.lib.stride_tricks.sliding_window_view(
            precip, peak_radius*2+1, axis=0
            ),
        axis=1,
        )
    m_precip = np.concatenate([
        np.full(peak_radius, False),
        m_precip,
        np.full(peak_radius, False),
        ])

    pdiff = np.diff(
        np.concatenate([[False], m_precip, [False]]).astype(int),
        )
    sixs0 = np.where(pdiff == 1)[0]
    sixsf = np.where(pdiff == -1)[0]

    sample_precip = []
    sample_peak_dist = []
    sample_slice = []
    sample_sensors = []
    sample_forcings = []
    sample_times = []
    sample_flags_forcings = []
    sample_flags_sensors = []
    sample_flags_precip = []
    max_num_sensors = -1
    max_num_hours = -1
    valid_depths = set()
    valid_sensors = set()
    for i in range(sixs0.size):
        six0 = sixs0[i]
        sixf = sixsf[i] + 1
        ## exclude sequences with NaN precip
        ## could do this in sample splitting
        sprecip = precip[six0:sixf]
        sflags = flags_sensors[six0:sixf]
        fflags = flags_forcings[six0:sixf]
        pflags = flags_precip[six0:sixf]
        stimes = times[six0:sixf]

        if np.any(np.isnan(sprecip)):
            #m_exclude[i] = True
            continue

        valid_samples = process_precipitation_sample(
            precip=sprecip,
            sensor_groups = {
                k:list(v.keys())
                for k,v in soilm_by_depth.items()
                },
            sensor_data = {
                sk:soilm_by_depth[dk][sk][six0:sixf]
                for dk in soilm_by_depth.keys()
                for sk in soilm_by_depth[dk].keys()
                },
            peak_radius=peak_radius,
            nan_threshold=radius_nan_threshold,
            min_num_sensors=min_num_depths,
            )

        for p,s,(ix0,ixf) in valid_samples:
            if p.size > max_num_hours:
                max_num_hours = p.size
            sample_precip.append(p)
            sample_slice.append((six0+ix0, six0+ixf, ixf-ix0))
            sample_sensors.append(s)
            sample_forcings.append(
                forcings[six0+ix0:six0+ixf]
                )
            sample_times.append(stimes[ix0:ixf])
            sample_flags_sensors.append(sflags[ix0:ixf])
            sample_flags_forcings.append(fflags[ix0:ixf])
            sample_flags_precip.append(pflags[ix0:ixf])

            peak_ixs = find_precipitation_peaks(p)

            dist = np.full((ixf-ix0,), 9999, dtype=np.uint16)
            for pix in peak_ixs:
                dist[pix] = 0
            for ix in range(1, ixf-ix0):
                dist[ix] = min(dist[ix], dist[ix-1]+1)
            for ix in range((ixf-ix0)-2, -1, -1):
                dist[ix] = min(dist[ix], dist[ix+1]+1)
            sample_peak_dist.append(dist)

            valid_depths.update(set(s.keys()))
            cur_sensors = [
                k for dk in s.keys()
                for k in s[dk].keys()
                ]
            if len(cur_sensors) > max_num_sensors:
                max_num_sensors = len(cur_sensors)
            valid_sensors.update(set(cur_sensors))

    ns = len(sample_precip)

    ## get labels with index positions determining the "id" and depth of each
    ## sensor in x_sensor_id
    labels_depths = list(sorted(valid_depths))
    labels_sensors = list(sorted(valid_sensors))

    x_precip = np.full(
        (ns, max_num_hours),
        np.nan,
        dtype=np.float32,
        )

    x_forcings = np.full(
        (ns, forcings.shape[-1], max_num_hours),
        np.nan,
        dtype=np.float32,
        )

    ## (sample, time, sensor)
    x_sensors = np.full(
        (ns, max_num_sensors, max_num_hours),
        np.nan,
        dtype=np.float32,
        )

    x_peak_distance = np.full(
        (ns, max_num_hours),
        np.nan,
        dtype=np.float32,
        )

    ## for each sensor, record the index associated with its sensor label
    ## and depth. (sample, sensor, label | depth)
    x_sensor_id = np.full(
        (ns, max_num_sensors, 2),
        np.nan,
        dtype=np.float32,
        )

    ## index (start, end, size) for each sample
    x_slices = np.full((ns, 3), 0, dtype=np.uint32)

    ## hourly timestamps for each sample
    x_times = np.empty((ns, max_num_hours), dtype="M8[h]")

    x_flags_sensors = np.full(
        (ns, max_num_sensors, max_num_hours), "", dtype=str
        )
    x_flags_forcings = np.full(
        (ns, forcings.shape[-1], max_num_hours), "", dtype=str
        )
    x_flags_precip = np.full((ns, 1, max_num_hours), "", dtype=str)

    for six,(p,slc,sdict,frc,t,pdist,sflg,fflg,pflg) in enumerate(zip(
            sample_precip, sample_slice, sample_sensors,
            sample_forcings, sample_times,sample_peak_dist,
            sample_flags_sensors, sample_flags_forcings, sample_flags_precip,
            )):

        x_slices[six] = np.array(slc)
        *_,n = slc ## sample size

        ## load precip data
        x_precip[six,:n] = p
        ## load timestamp data
        x_times[six,:n] = t
        x_forcings[six,:,:n] = frc.T ## (sample, variable, time)
        x_flags_forcings[six,:,:n] = fflg.T
        x_flags_precip[six,:,:n] = pflg
        x_peak_distance[six,:n] = pdist

        ## load sensor and sensor id data
        i = 0
        for dk in sdict.keys():
            for sk in sdict[dk].keys():
                x_sensors[six, i, :n] = sdict[dk][sk]
                depth_id = labels_depths.index(dk)
                sensor_id = labels_sensors.index(sk)
                x_sensor_id[six, i, 0] = sensor_id
                x_sensor_id[six, i, 1] = depth_id
                x_flags_sensors[six,i,:n] = sflg[:,sensor_id]
                i += 1

    zsamp.attrs.update({
        "labels":{
            "sensor":labels_sensors,
            "depth":labels_depths,
            "forcing":[precip_key, *labels_forcings],
            },
        "source":dict(zstn.attrs),
        })
    zsamp.create_array("times", data=x_times)
    zsamp.create_array("sensors", data=x_sensors)
    zsamp.create_array("flags_sensors", data=x_flags_sensors)
    zsamp.create_array("slices", data=x_slices)
    zsamp.create_array("sensor_ids", data=x_sensor_id)

    ## concatenate precip to forcings
    x_forcings = np.concatenate([x_precip[:,None], x_forcings ], axis=1)
    x_flags_forcings = np.concatenate([
        x_flags_precip, x_flags_forcings
        ], axis=1)
    zsamp.create_array("forcings", data=x_forcings)
    zsamp.create_array("flags_forcings", data=x_flags_forcings)
    zsamp.create_array("peak_distance", data=x_peak_distance)

    '''
    zout = zarr.open(zarr_store_out, path=sample_set, mode="a")
    skey = "_".join((network_key, station_key))
    if skey in zout.keys():
        del zout[skey]
    zout.create_group(skey)
    zout[skey].attrs.update({
        "sensor_labels":labels_sensors,
        "depth_labels":labels_depths,
        "forcing_labels":[precip_key, *labels_forcings],
        "source":dict(zstn.attrs),
        })
    zout[skey].create_array("times", data=x_times)
    zout[skey].create_array("sensors", data=x_sensors)
    zout[skey].create_array("flags_sensors", data=x_flags_sensors)
    zout[skey].create_array("slices", data=x_slices)
    zout[skey].create_array("sensor_ids", data=x_sensor_id)

    ## concatenate precip to forcings
    x_forcings = np.concatenate([x_precip[:,None], x_forcings ], axis=1)
    x_flags_forcings = np.concatenate([
        x_flags_precip, x_flags_forcings
        ], axis=1)
    zout[skey].create_array("forcings", data=x_forcings)
    zout[skey].create_array("flags_forcings", data=x_flags_forcings)

    nmax = -1
    for i,s in enumerate(x_slices[:,2]):
        cur_nans = np.count_nonzero(np.isnan(x_precip[i,:s]))
        if cur_nans > nmax:
            nmax = cur_nans

    '''
    return x_times.shape

if __name__=="__main__":
    zarr_src_path = Path("data/ismn_19900101_20261202.zarr")
    zarr_out_path = Path("data/ismn-precip-samples.zarr")

    #extract_networks = [
    #    "ARM",
    #    "SCAN",
    #    "USCRN",
    #    ]
    extract_networks = None

    exclude_stations = [
        "BeasleyLake",
        ]

    lat_range = (24.607, 39.478)
    lon_range = (-94.148, -73.233)

    sample_set = "pevent-southeast-r4-0"
    sample_notes = "precip-centered samples with valid sensor" + \
            "data on both sides of precip maxima. peak radius 4, " + \
            "and 50% nan allowed. Both good and suspect soil data allowed."

    ## minimum number of allowable samples to return for a station
    min_num_samples = 8
    ## hours before or after a precipitation peak to check for valid values,
    ## and number of dry hours that must precede precipitation events.
    peak_radius = 4

    ## maximum fraction of sensor values allowed to be NaN within peak_radius
    ## of a precipitation maximum.
    radius_nan_threshold = .5

    ## minimum number of different depths that must have valid sensors
    min_num_depths = 2

    ## ISMN flags allowed to pass through for precipitation
    allow_precip_flags = ["G"]

    ## ISMN flags allowed to pass through for sensors
    allow_sensor_flags = ["G", "S"]

    precip_key = "prcp_0_0"
    other_forcings_keys = ["tair_0_0", "tsoil_0_0"]

    overwrite_prev_samples = True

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
                "precip_key":precip_key,
                "other_forcings_keys":other_forcings_keys,
                "sample_set":sample_set,
                "peak_radius":peak_radius,
                "radius_nan_threshold":radius_nan_threshold,
                "min_num_depths":min_num_depths,
                "allow_precip_flags":allow_precip_flags,
                "allow_sensor_flags":allow_sensor_flags,
                "overwrite":overwrite_prev_samples,
                })

    zgrp_out = zarr.open(zarr_out_path, mode="a")
    if sample_set in zgrp_out.keys():
        #raise ValueError(f"Sample set {sample_set} already exists")
        del zgrp_out[sample_set]
    zgrp_out.create_group(sample_set)
    zgrp_out[sample_set].attrs.update({
        "sample_notes":sample_notes,
        "lat_range":lat_range,
        "lon_range":lon_range,
        "exclude_stations":exclude_stations,
        "extract_networks":extract_networks,

        "peak_radius":peak_radius,
        "radius_nan_threshold":radius_nan_threshold,
        "min_num_depths":min_num_depths,
        "allow_precip_flags":allow_precip_flags,
        "allow_sensor_flags":allow_sensor_flags,
        })

    if nworkers > 1:
        with Pool(nworkers) as pool:
            for a,r in pool.imap_unordered(mp_get_station_samples, args):
                print(f"Finished {a['network_key']} {a['station_key']}", r)
    else:
        for a,r in map(mp_get_station_samples, args):
            print(f"Finished {a['network_key']} {a['station_key']}", r)
