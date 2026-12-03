import numpy as np
import json
import zarr
import pickle as pkl
from datetime import datetime,timedelta,timezone
from multiprocessing import Pool
from pathlib import Path

def mp_ismn_pkl_to_zarr(args):
    return args,ismn_pkl_to_zarr(**args)

def ismn_pkl_to_zarr(
        zarr_path, pkl_path,
        time_chunk_size, time_shard_size,
        var_chunk_size, var_shard_size
        ):
    """ """
    _,ntwk,sname = pkl_path.stem.split("_")
    zgrp = zarr.open(zarr_path, mode="a")
    assert ntwk in zgrp.keys()
    if sname in zgrp[ntwk].keys():
        print(f"Overwriting {ntwk} {sname}")
        del zgrp[ntwk][sname]
    zgrp[ntwk].create_group(sname)
    zstn = zgrp[ntwk][sname]

    sdict = pkl.load(pkl_path.open("rb"))

    ## default to full dimension size as chunk if not provided
    nt,nv = sdict["data"].shape
    if time_chunk_size is None or time_shard_size is None:
        time_chunk_size = nt
        time_shard_size = nt
    if var_chunk_size is None or var_shard_size is None:
        var_chunk_size = nv
        var_shard_size = nv

    ## store time, data, and flag arrays in zarr
    zstn.create_array(
        "times",
        chunks=(time_chunk_size,),
        shards=(time_shard_size,),
        data=np.asarray(sdict["times"], dtype="M8[h]"),
        )
    flags = sdict["masks"]
    zstn.create_array(
        "flags",
        chunks=(time_chunk_size, var_chunk_size, 2),
        shards=(time_shard_size, var_shard_size, 2),
        shape=flags.shape,
        dtype="string",
        )
    zstn["flags"][...] = flags
    zstn.create_array(
        "data",
        chunks=(time_chunk_size, var_chunk_size),
        shards=(time_shard_size, var_shard_size),
        data=sdict["data"],
        )
    #zstn["times"][...] = np.asarray(sdict["times"], dtype="M8[h]")
    #zstn["flags"][...] = sdict["masks"]
    #zstn["data"][...] = sdict["data"]

    ## reorder and store metadata in zarr
    zstn.attrs.update({
        "network":sdict["network"],
        "station":sdict["station"],
        "labels":["_".join(map(str,v)) for v in sdict["labels"]],
        "latlon":sdict["location"][:2],
        "elevation":sdict["location"][2],
        "sensor_depths":{
            "_".join(map(str,k)):v["depth"]
            for k,v in sdict["sensor_meta"].items()
            },
        "sensor_names":{
            "_".join(map(str,k)):v["instrument"]
            for k,v in sdict["sensor_meta"].items()
            },
        "station_meta":{
            k:v for k,v in sdict["station_meta"].items()
            if k in [
                "clay_fraction", "sand_fraction", "silt_fraction",
                "saturation", "organic_carbon", "climate_KG",
                ]
            },
        "soil_texture":sdict["texture"].tolist(),
        })
    return True

if __name__=="__main__":
    src_pkl_dir = Path("data/station-pkls")
    zarr_out_path = Path(
        "/rgroup/watershed/COMMON_DATASETS/ismn_19900101_20261202.zarr"
        )
    extract_networks = [
        "ARM",
        "SCAN",
        "USCRN",
        ]
    time_chunk_size = 24 * 31
    time_shard_size = time_chunk_size * 100
    var_chunk_size = None
    var_shard_size = None
    nworkers = 16

    """ ------------( end normal configuration )------------ """

    assert not zarr_out_path.exists(), zarr_out_path.as_posix()

    zgrp = zarr.open(zarr_out_path, mode="a")

    args = []
    for p in src_pkl_dir.iterdir():
        _,ntwk,sname = p.stem.split("_")
        if ntwk not in extract_networks:
            continue
        if ntwk not in zgrp.keys():
            zgrp.create_group(ntwk)
        args.append({
            "zarr_path":zarr_out_path,
            "pkl_path":p,
            "time_chunk_size":time_chunk_size,
            "time_shard_size":time_shard_size,
            "var_chunk_size":var_chunk_size,
            "var_shard_size":var_shard_size,
            })

    with Pool(nworkers) as pool:
        for a,r in pool.imap_unordered(mp_ismn_pkl_to_zarr, args):
            print(f"Processed {a['pkl_path'].name}")
    print("finished")
