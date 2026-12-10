import pandas as pd
import numpy as np
import zarr
import copy
from pathlib import Path
from datetime import datetime
from pprint import pprint

from plotting import plot_timeseries

if __name__=="__main__":
    #zarr_path = Path("data/ismn-precip-samples.zarr")
    zarr_path = Path("data/ismn_19900101_20261202.zarr")
    #fig_dir = Path("figures/timeseries/all")
    #fig_dir = Path("figures/timeseries/southeast")
    fig_dir = Path("figures/samples/")

    #plot_sample_set = "pevent-southeast-r6-0"
    plot_sample_set = "pevent-southeast-r8-1"
    fig_dir = fig_dir.joinpath(plot_sample_set)

    plot_networks = [
        "ARM",
        "SCAN",
        "USCRN",
        ]

    plot_stations = [
        "Blackville-3-W",
        "Brewton-3-NNE",
        "Clanton-2-NE",
        "Crossville-7-NW",
        "Gainesville-2-NE",
        "Newton-5-ENE",
        "Selma-13-WNW",
        "Watkinsville-5-SSE",
        ]
    plot_stations = None

    mask_radius = 2

    seed = 200007221750
    plot_num_samples = 8

    sensor_y_buffer = .04

    save_figure = True
    show_figure = False

    fig_spec = {
        "figsize":(16,9),
        "share_x":True,
        "title":"{station_id} {coords} sample: {sample_index}" + \
                "\nmask radius: {mask_radius}",
        "constrained_layout":False,
        }

    x_spec = {
        "label":"Time",
        "formatter":None,
        "rotation":-45,
        }

    sensor_colors = [
        "black", "green", "navy", "orange", "cyan", "magenta", "gold",
        "slategrey", "maroon", "sandybrown", "black", "palegreen", "red",
        ]

    """ ------------( end normal configuration )------------ """

    if mask_radius is None:
        mask_radius = -1

    fig_dir.mkdir(parents=True, exist_ok=True)

    rng = np.random.default_rng(seed=seed)

    zgrp = zarr.open(zarr_path, mode="r")

    plot_keys = []
    for nk in zgrp.keys():
        if not plot_networks is None and nk not in plot_networks:
            continue
        for sk in zgrp[nk].keys():
            if not plot_stations is None and sk not in plot_stations:
                continue
            if "samples" not in zgrp[nk][sk].keys():
                continue
            if plot_sample_set not in zgrp[nk][sk]["samples"].keys():
                continue
            plot_keys.append((nk, sk))

    for nk,stk in plot_keys:
        zstn = zgrp[nk][stk]["samples"][plot_sample_set]
        coords = zgrp[nk][stk].attrs["latlon"]

        ## extract the data for a given number of samples
        l_sensor = zstn.attrs["labels"]["sensor"]
        l_depths = zstn.attrs["labels"]["depth"]
        l_forcings = zstn.attrs["labels"]["forcing"]
        nsamples = min(zstn["forcings"].shape[0], plot_num_samples)
        sixs = rng.choice(
            zstn["forcings"].shape[0],
            size=nsamples,
            replace=False,
            )
        x_forcings = zstn["forcings"][...][sixs]
        x_times = zstn["times"][...][sixs]
        x_sensor = zstn["sensors"][...][sixs]
        x_dist = zstn["peak_distance"][...][sixs]
        x_sizes = zstn["slices"][...][sixs, 2]
        x_sensor_info = zstn["sensor_ids"][...][sixs]
        x_sflags = zstn["flags_sensors"][...][sixs]
        x_sensor_ixs = x_sensor_info[...,0]
        x_depth_ixs = x_sensor_info[...,1]
        ix_precip = l_forcings.index("prcp_0_0")
        '''
        pprint([
            f"{x_precip.shape=}",
            f"{x_times.shape=}",
            f"{x_sensor.shape=}",
            f"{x_sizes.shape=}",
            f"{x_sensor_info.shape=}",
            f"{x_sensor_ixs.shape=}",
            f"{x_depth_ixs.shape=}",
            ])
        '''

        parent_pane_spec = [
            {
                "title":"Precipitation (mm)",
                "height_ratio":1,
                "y_groups":[
                    {
                        "label":"Precip (mm)",
                        "color":"blue",
                        "tick_position":"left",
                        "limits":[0, 20],
                        "series":[
                            {
                                "key":"precip",
                                "label":"Precipitation (mm)",
                                "color":"blue",
                                "linestyle":"-",
                                "linewidth":1.8,
                                }
                            ],
                        },
                    ],
                },
            ]

        for six in range(nsamples):

            n = x_sizes[six]
            data = {
                "times":x_times[six,:n],
                "precip":x_forcings[six,ix_precip,:n],
                }
            depths_sensor_dict = {}
            for src_ix,(dix,iix) in enumerate(zip(
                    x_depth_ixs[six],
                    x_sensor_ixs[six]
                    )):
                if np.isnan(iix):
                    break
                tmp_depth_label = l_depths[int(dix)]
                tmp_sensor_label = l_sensor[int(iix)]
                d = float(tmp_depth_label)
                if d not in depths_sensor_dict.keys():
                    depths_sensor_dict[d] = []
                depths_sensor_dict[d].append(tmp_sensor_label)
                dist = x_dist[six, :n]

                m_flagd = (x_sflags[six, src_ix, :n] == "D") \
                        & np.isfinite(x_sensor[six, src_ix, :n])
                m_flagc = (x_sflags[six, src_ix, :n] == "C") \
                        & np.isfinite(x_sensor[six, src_ix, :n])

                m_dist = dist < mask_radius
                m_mask = m_dist & ~m_flagd & ~m_flagc
                tmp_mask = np.convolve(
                    m_mask.astype(int),
                    np.array([True, True]).astype(int),
                    mode="valid"
                    ) > 0
                m_mask_expand = m_mask.copy()
                m_mask_expand[1:] = tmp_mask
                m_mask_expand[:-1] |= tmp_mask

                tmp_flagc = np.convolve(
                    m_flagc.astype(int),
                    np.array([True, True]).astype(int),
                    mode="valid"
                    ) > 0
                m_flagc[1:] = tmp_flagc
                m_flagc[:-1] |= tmp_flagc

                tmp_flagd = np.convolve(
                    m_flagd.astype(int),
                    np.array([True, True]).astype(int),
                    mode="valid"
                    ) > 0
                m_flagd[1:] = tmp_flagd
                m_flagd[:-1] |= tmp_flagd

                data[tmp_sensor_label] = np.where(
                    ~m_mask, x_sensor[six, src_ix, :n], np.nan,
                    )

                data[tmp_sensor_label+"_masked"] = np.where(
                    m_mask_expand, x_sensor[six, src_ix, :n], np.nan,
                    )

                if np.any(m_flagd):
                    data[tmp_sensor_label+"_d_flag"] = np.where(
                        m_flagd, x_sensor[six, src_ix, :n], np.nan,
                        )

                if np.any(m_flagc):
                    data[tmp_sensor_label+"_c_flag"] = np.where(
                        m_flagc, x_sensor[six, src_ix, :n], np.nan,
                        )

            df = pd.DataFrame(data)
            df = df.set_index("times")

            nsensors = 0
            pane_spec = copy.deepcopy(parent_pane_spec)
            for dk in sorted(depths_sensor_dict.keys()):
                pane_spec.append({
                    "title":f"Soil Moisture ({float(dk)*100} cm)",
                    "height_ratio":1,
                    "y_groups":[{
                        "label":f"VSM ({float(dk)*100} cm)",
                        "color":"black",
                        "tick_position":"left",
                        #"limits":[0., .6],
                        "series":[],
                        }],
                    })

                vmin = 99999999
                vmax = -99999999
                for cix,sk in enumerate(sorted(depths_sensor_dict[dk])):
                    pane_spec[-1]["y_groups"][0]["series"].append({
                        "key":sk+"_masked",
                        "label":"masked "+sk,
                        "color":sensor_colors[-1*(cix+1)],
                        "linestyle":"--",
                        "linewidth":1.6,
                        })

                    flag_key = sk + "_c_flag"
                    if flag_key in df.keys():
                        pane_spec[-1]["y_groups"][0]["series"].append({
                            "key":flag_key,
                            "label":"implausible "+sk,
                            "color":sensor_colors[-1*(cix+2)],
                            "linestyle":":",
                            "linewidth":1.6,
                            })
                        if np.nanmin(df[sk]) < vmin:
                            vmin = np.nanmin(df[flag_key])
                        if np.nanmax(df[sk]) > vmax:
                            vmax = np.nanmax(df[flag_key])

                    flag_key = sk + "_d_flag"
                    if flag_key in df.keys():
                        pane_spec[-1]["y_groups"][0]["series"].append({
                            "key":flag_key,
                            "label":"dubious "+sk,
                            "color":sensor_colors[-1*(cix+3)],
                            "linestyle":":",
                            "linewidth":1.6,
                            })
                        if np.nanmin(df[flag_key]) < vmin:
                            vmin = np.nanmin(df[flag_key])
                        if np.nanmax(df[flag_key]) > vmax:
                            vmax = np.nanmax(df[flag_key])

                    pane_spec[-1]["y_groups"][0]["series"].append({
                        "key":sk,
                        "label":sk,
                        "color":sensor_colors[cix],
                        "linestyle":"-",
                        "linewidth":1.6,
                        })

                    if np.nanmin(df[sk]) < vmin:
                        vmin = np.nanmin(df[sk])
                    if np.nanmax(df[sk]) > vmax:
                        vmax = np.nanmax(df[sk])
                    if np.nanmin(df[sk+"_masked"]) < vmin:
                        vmin = np.nanmin(df[sk])
                    if np.nanmax(df[sk+"_masked"]) > vmax:
                        vmax = np.nanmax(df[sk])
                    nsensors += 1
                vmin -= sensor_y_buffer
                vmax += sensor_y_buffer

                pane_spec[-1]["y_groups"][0]["limits"] = [vmin, vmax]

            print(
                "times:", n,
                "depths:", len(depths_sensor_dict.keys()),
                "sensors:", nsensors,
                )

            tmp_fig_spec = fig_spec.copy()
            tmp_fig_spec["title"] = tmp_fig_spec["title"].format(
                    station_id=f"{nk} {stk}",
                    sample_index=sixs[six],
                    coords=tuple(coords),
                    mask_radius=mask_radius,
                    )
            fig_path = None if not save_figure else \
                fig_dir.joinpath(
                    f"sample_{plot_sample_set}_{nk}_{stk}_{sixs[six]}.png"
                    )

            plot_timeseries(
                data=df,
                plot_spec={
                    "figure":tmp_fig_spec,
                    "x":x_spec,
                    "panes":pane_spec,
                    },
                fig_path=fig_path,
                show=show_figure,
                )


    '''
        for six in range(nsamples):
            tmp_fig_spec = fig_spec.copy()
            tmp_fig_spec["title"] = tmp_fig_spec["title"].format(
                    station_id=nsk.replace("_", " "),
                    sample_index=sixs[six],
                    coords=tuple(coords),
                    )
            fig_path = None if not save_figure else \
                fig_dir.joinpath(
                    f"sample_{plot_sample_set}_{nsk}_{sixs[six]}.png"
                    )
            df = pd.DataFrame({
                vk:data[six,:,vix]
                for vix,vk in enumerate(vlabels)
                })
            df["times"] = times[six]
            df = df.set_index("times")
            plot_timeseries(
                data=df,
                plot_spec={
                    "figure":tmp_fig_spec,
                    "x":x_spec,
                    "panes":pane_spec,
                    },
                fig_path=fig_path,
                show=show_figure,
                )
    '''
