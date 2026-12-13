import csv
import json
import math
import os
from classes import Wafer,Defect
from sklearn.decomposition import PCA
from sklearn.cluster import DBSCAN
import numpy as np
import pandas as pd

R=150

def Ring(defects, used):
    r=[]
    h1=30
    h2=120
    sector_size=(2*math.pi)/24
    for idx, d in enumerate(defects):
        if idx in used:
            continue
        p = [d.x, d.y]
        distance=(p[0]**2+p[1]**2)**0.5
        if distance<=147:
            angle = math.atan2(p[1],p[0]) % (2 * math.pi)
            sector_id = int(angle // sector_size)%24
            r.append([p,distance,sector_id,idx])
    r.sort(key=lambda item:item[1])
    if len(r)<45:
        return []
    buckets=[]
    left=0
    window_sum=0
    sum_sqr = 0.0
    sec_count = [0] * 24
    active_sec=0
    for right in range(len(r)):
        window_sum+=r[right][1]
        sum_sqr+=(r[right][1]*r[right][1])
        if sec_count[r[right][2]]==0:
            active_sec+=1
        sec_count[r[right][2]]+=1

        while(left<=right):
            window_len=right-left+1
            avg=window_sum/window_len
            if (h1<=avg<h2) and (avg-r[left][1])<=5 and (r[right][1]-avg)<=5:
                break
            window_sum-=r[left][1]
            sum_sqr-=(r[left][1]*r[left][1])
            sec_count[r[left][2]]-=1
            if sec_count[r[left][2]]==0:
                active_sec-=1
            left+=1

        if (right-left+1) >= 45 and active_sec>=19:
            r0=window_sum/(right-left+1)
            var=max(0.0,(sum_sqr / (right-left+1)) - (r0 * r0))
            if var<=9:
                for k in range(left, right+1):
                    used.add(r[k][3])
                ratio = r0 / R
                if ratio < 0.5:
                    buckets.append("Inner")
                elif ratio < 0.7:
                    buckets.append("Mid")
                else:
                    buckets.append("Outer")
                left=right+1
                window_sum=0
                sum_sqr=0.0
                sec_count=[0]*24
                active_sec=0
    return buckets

def edgeRing(defects, used):
    r=[]
    h1=120
    h2=142.5
    sector_size=(2*math.pi)/24
    for idx, d in enumerate(defects):
        if idx in used:
            continue
        p = [d.x, d.y]
        distance=(p[0]**2+p[1]**2)**0.5
        if distance<=147:
            angle = math.atan2(p[1], p[0]) % (2 * math.pi)
            sector_id = int(angle // sector_size)%24
            r.append([p,distance,sector_id,idx])
    r.sort(key=lambda item:item[1])
    if len(r)<45:
        return []
    buckets=[]
    left=0
    window_sum=0
    sum_sqr = 0.0
    sec_count = [0] * 24
    active_sec=0
    for right in range(len(r)):
        window_sum+=r[right][1]
        sum_sqr+=(r[right][1]*r[right][1])
        if sec_count[r[right][2]]==0:
            active_sec+=1
        sec_count[r[right][2]]+=1

        while(left<=right):
            window_len=right-left+1
            avg=window_sum/window_len
            if (h1<=avg<=h2) and (avg-r[left][1])<=5 and (r[right][1]-avg)<=5:
                break
            window_sum-=r[left][1]
            sum_sqr-=(r[left][1]*r[left][1])
            sec_count[r[left][2]]-=1
            if sec_count[r[left][2]]==0:
                active_sec-=1
            left+=1

        if (right-left+1) >= 45 and active_sec>=19:
            r0=window_sum/(right-left+1)
            var=max(0.0,(sum_sqr / (right-left+1)) - (r0 * r0))
            if var<=9:
                for k in range(left, right+1):
                    used.add(r[k][3])
                buckets.append("")
                left=right+1
                window_sum=0
                sum_sqr=0.0
                sec_count=[0]*24
                active_sec=0
    return buckets

def Cluster(defects, used):
    dist=[]
    orig_indices=[]
    for idx, d in enumerate(defects):
        if idx in used:
            continue
        p = [d.x, d.y]
        distance=(p[0]**2+p[1]**2)**0.5
        if distance<=147:
            dist.append(p)
            orig_indices.append(idx)
    if len(dist)<15:
        return []
    valid_point=np.array(dist)
    labels=DBSCAN(eps=11.0,min_samples=2,metric="euclidean").fit_predict(valid_point)
    buckets=[]
    for label in set(labels):
        if label==-1:
            continue
        mask = (labels == label)
        cluster_pts = valid_point[mask]
        if len(cluster_pts)<15:
            continue
        pca=PCA(n_components=2).fit(cluster_pts)
        l1, l2 = pca.explained_variance_
        if l2 == 0:
            continue
        pca_aspect = np.sqrt(l1 / l2)
        if pca_aspect <= 2.0:
            for i, m in enumerate(mask):
                if m:
                    used.add(orig_indices[i])
            cx, cy = np.mean(cluster_pts, axis=0)
            if cx >= 0 and cy >= 0:
                buckets.append("Q1")
            elif cx < 0 and cy >= 0:
                buckets.append("Q2")
            elif cx < 0 and cy < 0:
                buckets.append("Q3")
            else:
                buckets.append("Q4")
    return buckets

def Scratch(defects, used):
    dist=[]
    orig_indices=[]
    for idx, d in enumerate(defects):
        if idx in used:
            continue
        p = [d.x, d.y]
        distance=(p[0]**2+p[1]**2)**0.5
        if distance<=147:
            dist.append(p)
            orig_indices.append(idx)
    if len(dist)<15:
        return []
    valid_point=np.array(dist)
    labels=DBSCAN(eps=11.0,min_samples=2,metric="euclidean").fit_predict(valid_point)
    buckets=[]
    for label in set(labels):
        if label==-1:
            continue
        mask = (labels == label)
        cluster_pts = valid_point[mask]
        if len(cluster_pts)<15:
            continue
        pca=PCA(n_components=2)
        project=pca.fit_transform(cluster_pts)
        pc1=project[:,0]
        pc2=project[:,1]
        length=max(pc1)-min(pc1)
        width=max(pc2)-min(pc2)
        if width==0:
            continue
        pca_aspect=length/width
        if pca_aspect >=6.0 and length>=60 and width<=4:
            for i, m in enumerate(mask):
                if m:
                    used.add(orig_indices[i])
            vx, vy = pca.components_[0]
            angle = math.degrees(math.atan2(vy, vx)) % 180.0
            if angle < 22.5 or angle >= 157.5:
                buckets.append("H")
            elif angle < 67.5:
                buckets.append("D1")
            elif angle < 112.5:
                buckets.append("V")
            else:
                buckets.append("D2")
    return buckets

def write_csv(wid, detected, output_filename):
    os.makedirs(os.path.dirname(output_filename), exist_ok=True)
    with open(output_filename, "w", newline="") as ofile:
        writer = csv.writer(ofile)
        writer.writerow(["waferID", "patternID", "patternName", "bucket"])
        if not detected:
            writer.writerow([wid, "", "Random", ""])
            return

        detected.sort(key=lambda item: (item[0], item[1]))
        code_map = {"Ring": "R", "EdgeRing": "ER", "Cluster": "C", "Scratch": "S"}
        counts = {"Ring": 0, "EdgeRing": 0, "Cluster": 0, "Scratch": 0}

        for pattern_name, bucket in detected:
            counts[pattern_name] += 1
            pattern_id = f"{wid}-{code_map[pattern_name]}{counts[pattern_name]}"
            writer.writerow([wid, pattern_id, pattern_name, bucket])

def detect_pattern(w, output_filename):
    used=set()
    r = Ring(w.defects, used) if w.total_defect>=45 else []
    er = edgeRing(w.defects, used) if w.total_defect>=45 else []
    c = Cluster(w.defects, used) if w.total_defect>=15 else []
    s = Scratch(w.defects, used) if w.total_defect>=15 else []

    detected = []
    for b in r:
        detected.append(("Ring", b))
    for b in er:
        detected.append(("EdgeRing", b))
    for b in c:
        detected.append(("Cluster", b))
    for b in s:
        detected.append(("Scratch", b))

    write_csv(w.wid, detected, output_filename)
    print(w.wid, len(r), len(er), len(c), len(s))

def read_json(input_filename, output_filename):
    with open (input_filename,"r") as ifile:
        input=json.load(ifile)
    waf=input['metadata']
    w=Wafer(waf['waferID'],waf['lotID'],waf['processID'],waf['processSequence'],waf['notchPosition'],waf['totalDefects'])
    det=input['defectList']
    for d in det:
        d_obj=Defect(d['defectID'],d['x'],d['y'])
        w.add_defect(d_obj)
    detect_pattern(w, output_filename)

for i in range(1,21):
    out_file = f"M1/output/TestCase_1_{i}.csv"
    if i<10:
        read_json(f"M1/T0{i}.json", out_file)
    else:
        read_json(f"M1/T{i}.json", out_file)
