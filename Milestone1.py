import json
import math
from classes import Wafer,Defect
from sklearn.decomposition import PCA
from sklearn.cluster import DBSCAN
import numpy as np

R=150

def Ring(defects):
    points=[]
    for d in defects:
        points.append([d.x,d.y])
    r=[]
    h1=30
    h2=120
    sector_size=(2*math.pi)/24
    for p in points:
        distance=(p[0]**2+p[1]**2)**0.5
        if distance<=147:
            angle = math.atan2(p[0],p[1]) % (2 * math.pi)
            sector_id = int(angle // sector_size)%24
            r.append([p,distance,sector_id])
    r.sort(key=lambda item:item[1])
    if len(r)<45:
        return 0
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
                return 1
    return 0

def edgeRing(defects):
    points=[]
    for d in defects:
        points.append([d.x,d.y])
    r=[]
    h1=120
    h2=142.5
    sector_size=(2*math.pi)/24
    for p in points:
        distance=(p[0]**2+p[1]**2)**0.5
        if distance<=147:
            angle = math.atan2(p[0], p[1]) % (2 * math.pi)
            sector_id = int(angle // sector_size)%24
            r.append([p,distance,sector_id])
    r.sort(key=lambda item:item[1])
    if len(r)<45:
        return 0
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
                return 1
    return 0

def Cluster(defects):
    points=[]
    for d in defects:
        points.append([d.x,d.y])
    dist=[]
    for p in points:
        distance=(p[0]**2+p[1]**2)**0.5
        if distance<=147:
            dist.append(p)
    valid_point=np.array(dist)
    labels=DBSCAN(eps=11.0,min_samples=2,metric="euclidean").fit_predict(valid_point)
    for label in set(labels):
        if label==-1:
            continue
        cluster_pts = valid_point[labels == label]
        if len(cluster_pts)<15:
            continue
        pca=PCA(n_components=2).fit(cluster_pts)
        l1, l2 = pca.explained_variance_
        if l2 == 0:  # Collinear points (infinite aspect ratio -> fails <= 2.0)
            continue
        pca_aspect = np.sqrt(l1 / l2)
        if pca_aspect <= 2.0:
            return 1
    return 0

def Scratch(defects):
    points=[]
    for d in defects:
        points.append([d.x,d.y])
    dist=[]
    for p in points:
        distance=(p[0]**2+p[1]**2)**0.5
        if distance<=147:
            dist.append(p)
    valid_point=np.array(dist)
    labels=DBSCAN(eps=11.0,min_samples=2,metric="euclidean").fit_predict(valid_point)
    for label in set(labels):
            if label==-1:
                continue
            cluster_pts = valid_point[labels == label]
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
                return 1
    return 0

def detect_pattern(w):
    if w.total_defect>=45:
        r=Ring(w.defects)
    else:
        r=0
    if w.total_defect>=45:
        er=edgeRing(w.defects)
    else:
        er=0
    if w.total_defect>=15:
        c=Cluster(w.defects)
    else:
        c=0
    if w.total_defect>=15:
        s=Scratch(w.defects)
    else:
        s=0
    print()
    print(w.wid,r,er,c,s)

    
def read_json(input_filename):
    with open (input_filename,"r") as ifile:
        input=json.load(ifile)
    waf=input['metadata']
    w=Wafer(waf['waferID'],waf['lotID'],waf['processID'],waf['processSequence'],waf['notchPosition'],waf['totalDefects'])
    det=input['defectList']
    for d in det:
        d_obj=Defect(d['defectID'],d['x'],d['y'])
        w.add_defect(d_obj)
    detect_pattern(w)

for i in range(1,21):
    if i<10:
        read_json(f"M1/T0{i}.json")
    else:
        read_json(f"M1/T{i}.json")