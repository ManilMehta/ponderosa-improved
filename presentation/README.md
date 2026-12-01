# PONDEROSA V3 results page

`index.html` is a self-contained page (open it in a browser, no server needed) covering
PONDEROSA's features, the one-command runner, and the SacMEGA, 1000 Genomes and macaque runs,
with editable relationship graphs (drag, rename, connect, relabel, delete, filter, export SVG/JSON).

Rebuild after downloading the HIVE export (`hive/export_results.sh`):

    tar xzf ponderosa_results_export.tar.gz
    python presentation/build.py --export ponderosa_results_export

`data/` (participant-level SacMEGA calls) is not committed. SacMEGA IDs are replaced with
neutral labels unless `--real-ids` is passed (private copies only).
