"""check_plx_duration.py
Diagnostic tool for Plexon PLX file recording duration and spike counts.
Quickly inspects hardware header, start/stop timestamps, and event channels.
"""

import argparse
from pathlib import Path

def inspect_plx(plx_path_str: str):
    plx_path = Path(plx_path_str)
    if not plx_path.exists():
        print(f"[ERROR] File not found: {plx_path}")
        return

    file_size_gb = plx_path.stat().st_size / (1024 ** 3)
    print("=" * 70)
    print("  PLEXON PLX RECORDING HARDWARE DIAGNOSTIC REPORT")
    print("=" * 70)
    print(f"File Path    : {plx_path.resolve()}")
    print(f"File Size    : {file_size_gb:.2f} GB ({plx_path.stat().st_size:,} bytes)")

    try:
        from neo.rawio.plexonrawio import PlexonRawIO
    except ImportError:
        print("[ERROR] neo package is required. Run 'pip install neo' first.")
        return

    print("Parsing PLX header and block index...")
    reader = PlexonRawIO(filename=str(plx_path))
    reader.parse_header()

    sr = float(reader._global_ssampling_rate)
    print(f"Clock Rate   : {sr:,.1f} Hz (Plexon ADFrequency)")

    # Read start datetime from annotations
    try:
        rec_dt = reader.raw_annotations["blocks"][0]["segments"][0].get("rec_datetime")
        print(f"Session Start: {rec_dt}")
    except Exception:
        pass

    # Inspect Spike channels
    n_spikes_total = 0
    min_ts = None
    max_ts = None
    active_chans = 0

    for ch_idx, (chan_id, unit_id) in enumerate(reader.internal_unit_ids):
        count = reader.spike_count(0, 0, ch_idx)
        if count > 0:
            active_chans += 1
            n_spikes_total += count
            ts = reader.get_spike_timestamps(0, 0, ch_idx)
            if len(ts) > 0:
                first_t = int(ts[0])
                last_t = int(ts[-1])
                min_ts = first_t if min_ts is None else min(min_ts, first_t)
                max_ts = last_t if max_ts is None else max(max_ts, last_t)

    print(f"Active Streams: {active_chans} channels with spikes")
    print(f"Total Spikes : {n_spikes_total:,}")

    # Inspect Event channels for hardware Stop
    stop_event_sec = None
    if "event_channels" in reader.header:
        for ev_idx, ev_info in enumerate(reader.header["event_channels"]):
            ev_name = ev_info["name"].strip()
            ev_count = reader.event_count(0, 0, ev_idx)
            if ev_count > 0:
                ev_ts, _, _ = reader.get_event_timestamps(0, 0, ev_idx)
                if len(ev_ts) > 0:
                    last_ev_sec = float(ev_ts[-1]) / sr
                    print(f"Event '{ev_name}' ({ev_count} events): last at {last_ev_sec:.2f} s")
                    if "stop" in ev_name.lower():
                        stop_event_sec = last_ev_sec

    # Continuous stream check (TETFP)
    lfp_dur_sec = None
    n_streams = reader.signal_streams_count()
    if n_streams > 0:
        for s_idx in range(n_streams):
            stream_info = reader.header["signal_streams"][s_idx]
            stream_id = stream_info["id"]
            stream_size = reader.get_signal_size(0, 0, s_idx)
            stream_channels = [
                ch for ch in reader.header["signal_channels"]
                if ch["stream_id"] == stream_id
            ]
            if len(stream_channels) > 0 and stream_size > 0:
                stream_sr = float(stream_channels[0]["sampling_rate"])
                stream_dur = stream_size / stream_sr
                print(f"Continuous Stream '{stream_id}': {stream_size:,} samples @ {stream_sr} Hz = {stream_dur:.2f} s ({stream_dur/3600:.2f} h)")
                if lfp_dur_sec is None:
                    lfp_dur_sec = stream_dur

    print("-" * 70)
    if max_ts is not None:
        first_sec = min_ts / sr
        last_sec = max_ts / sr
        span_sec = (max_ts - min_ts) / sr
        print(f"First Spike Timestamp : {min_ts:,} ({first_sec:.2f} s)")
        print(f"Last Spike Timestamp  : {max_ts:,} ({last_sec:.2f} s = {last_sec/60:.1f} min = {last_sec/3600:.2f} hours)")
        print(f"Spike Span Duration   : {span_sec:.2f} s ({span_sec/3600:.2f} hours)")
        mean_rate = n_spikes_total / span_sec if span_sec > 0 else 0
        print(f"Global Firing Rate    : {mean_rate:,.1f} spikes/sec ({mean_rate/64:.2f} Hz/channel across 64 ch)")

    print("=" * 70)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Inspect Plexon .plx recording duration, clock rate, spike counts, and continuous LFP streams.",
    )
    parser.add_argument("plx_path", help="Path to Plexon .plx file.")
    args = parser.parse_args()
    inspect_plx(args.plx_path)
