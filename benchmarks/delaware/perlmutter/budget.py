"""Reconcile exclusive CPU jobs against a node-hour ceiling before submission.

Input is a pipe-separated Slurm sacct -X -P export for these jobs only, with
JobID,State,Account,ElapsedRaw,AllocNodes,ReqNodes,TimelimitRaw. Each ID comes
from an independent local submission receipt passed with --jobs.
"""
import argparse
import csv
import json
from pathlib import Path

FINISHED = {"COMPLETED","CANCELLED","DEADLINE","FAILED","NODE_FAIL","OUT_OF_MEMORY",
            "PREEMPTED","TIMEOUT","BOOT_FAIL","REVOKED"}


def reconcile(rows, jobs, allocation, cap, request=0):
    if not jobs or len(jobs)!=len(set(jobs)) or request<0 or cap<=0:
        raise ValueError("invalid allocation, job list or request")
    seen = set()
    spent = reserved = 0
    for row in rows:
        job = row["JobID"]
        if job not in jobs or row["Account"]!=allocation or job in seen:
            raise ValueError(f"unexpected job, allocation or repeated row for {job}")
        seen.add(job)
        state = row["State"].split()[0].rstrip("+")
        nodes = int(row["AllocNodes"])
        expected = int(row["ReqNodes"])
        elapsed = int(row["ElapsedRaw"])
        if min(elapsed,nodes)<0 or expected<1:
            raise ValueError("invalid Slurm resources")
        if state in FINISHED:
            if elapsed and not nodes:
                raise ValueError(f"missing nodes for {job}")
            spent += elapsed*nodes
        else:
            seconds = 60*int(row["TimelimitRaw"])
            if seconds<=0:
                raise ValueError(f"unbounded job {job}")
            reserved += max(elapsed,seconds)*max(nodes,expected)
    if seen!=set(jobs):
        raise ValueError("missing scheduler records")
    left = cap*3600-spent-reserved-request
    return {"closed_node_seconds":spent,"open_max_node_seconds":reserved,
            "proposed_node_seconds":request,"remaining_node_hours":left/3600,
            "within_ceiling":left>=0}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("ledger",type=Path)
    p.add_argument("--account",required=True)
    p.add_argument("--jobs",required=True,help="comma-separated receipt IDs")
    p.add_argument("--cap",type=int,default=500)
    p.add_argument("--request",type=int,default=0,help="sum(nodes times seconds) for new jobs")
    args=p.parse_args()
    with args.ledger.open(encoding="utf-8-sig") as src:
        report=reconcile(csv.DictReader(src,delimiter="|"),args.jobs.split(","),
                         args.account,args.cap,args.request)
    print(json.dumps(report,indent=2))
    if not report["within_ceiling"]:
        raise SystemExit(1)
