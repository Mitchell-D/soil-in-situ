import numpy as np
import zarr
from pathlib import Path
from datetime import datetime,timedelta
from multiprocessing import Pool

from hourly_sample_cleanup import process_precipitation_sample

def mp_get_station_samples(args):
    return args,get_station_samples(**args)

def get_station_samples(
        zarr_store_src, zarr_store_out, network_key, station_key, sample_set,
        peak_radius=8,
        radius_nan_threshold=.5,
        min_num_depths=2,
        allow_precip_flags=["G"],
        allow_sensor_flags=["G", "S"],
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
            )))[1])) < min_num_depths:
        print(f"Ignoring station with too few soil sensors: {zarr_path}")
        return None

    vix_precip = vlabels.index("prcp_0_0")


    data = zstn["data"][...][:,vixs]
    flags = zstn["flags"][...][:,vixs,0]
    times = zstn["times"][...]


    precip = data[:,vix_precip]
    pflags = flags[:,vix_precip]

    ## apply flagging rules to precipitation
    m_pflag = np.full(precip.size, False)
    for apf in allow_precip_flags:
        m_pflag |= (pflags == apf)
    precip[~m_pflag] = np.nan

    ## arrange sensor values by depth and sensor key, and apply masking rules
    vix_soilm,vk_soilm = zip(*[
        (vix,vk) for vix,vk in enumerate(vlabels)
        if vk.split("_")[0] == "soilm"
        ])
    soilm_by_depth = {}
    for vix,vk in zip(vix_soilm,vk_soilm):
        d = float(np.average(zstn.attrs["sensor_depths"][vk]))
        if d not in soilm_by_depth.keys():
            soilm_by_depth[d] = {}
        sdata = data[:,vix]

        ## apply masking rules by the flags allowed
        m_sflag = np.full(sdata.size, False)
        for asf in allow_sensor_flags:
            m_sflag |= (flags[:,vix] == asf)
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
    sample_slice = []
    sample_sensors = []
    sample_times = []
    sample_flags = []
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
        sflags = flags[six0:sixf]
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
            sample_times.append(stimes[ix0:ixf])
            sample_flags.append(sflags[ix0:ixf])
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

    ## (sample, time, sensor)
    x_sensors = np.full(
        (ns, max_num_hours, max_num_sensors),
        np.nan,
        dtype=np.float32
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

    x_flags = np.full((ns, max_num_hours), "", dtype=str)

    for six,(p,slc,sensors,t,flg) in enumerate(zip(
            sample_precip, sample_slice, sample_sensors,
            sample_times, sample_flags,
            )):

        x_slices[six] = np.array(slc)
        *_,n = slc ## sample size

        ## load precip data
        x_precip[six,:n] = p
        ## load timestamp data
        x_times[six,:n] = t

        ## load sensor and sensor id data
        i = 0
        for dk in sensors.keys():
            for sk in sensors[dk].keys():
                x_sensors[six, :n, i] = sensors[dk][sk]
                depth_id = labels_depths.index(dk)
                sensor_id = labels_sensors.index(sk)
                x_sensor_id[six, i, 0] = sensor_id
                x_sensor_id[six, i, 1] = depth_id
                i += 1

    zout = zarr.open(zarr_store_out, path=sample_set, mode="a")
    skey = "_".join((network_key, station_key))
    if skey in zout.keys():
        del zout[skey]
    zout.create_group(skey)
    zout[skey].attrs.update({
        "sensor_labels":labels_sensors,
        "depth_labels":labels_depths,
        "source":dict(zstn.attrs),
        })
    zout[skey].create_array("times", data=x_times)
    zout[skey].create_array("sensors", data=x_sensors)
    zout[skey].create_array("flags", data=x_flags)
    zout[skey].create_array("slices", data=x_slices)
    zout[skey].create_array("sensor_ids", data=x_sensor_id)
    zout[skey].create_array("precip", data=x_precip)

    nmax = -1
    for i,s in enumerate(x_slices[:,2]):
        cur_nans = np.count_nonzero(np.isnan(x_precip[i,:s]))
        if cur_nans > nmax:
            nmax = cur_nans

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

    sample_set = "pevent-southeast-r8-0"
    sample_notes = "precip-centered samples with valid sensor" + \
            "data on both sides of precip maxima. peak radius 8, " + \
            "and 25% nan allowed. Both good and suspect soil data allowed."

    ## minimum number of allowable samples to return for a station
    min_num_samples = 8
    ## hours before or after a precipitation peak to check for valid values,
    ## and number of dry hours that must precede precipitation events.
    peak_radius = 8

    ## maximum fraction of sensor values allowed to be NaN within peak_radius
    ## of a precipitation maximum.
    radius_nan_threshold = .25

    ## minimum number of different depths that must have valid sensors
    min_num_depths = 2

    ## ISMN flags allowed to pass through for precipitation
    allow_precip_flags = ["G"]

    ## ISMN flags allowed to pass through for sensors
    allow_sensor_flags = ["G", "S"]

    nworkers = 5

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
                "peak_radius":peak_radius,
                "radius_nan_threshold":radius_nan_threshold,
                "min_num_depths":min_num_depths,
                "allow_precip_flags":allow_precip_flags,
                "allow_sensor_flags":allow_sensor_flags,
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
