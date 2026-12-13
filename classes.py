class Defect:
    def __init__(self,id,x,y):
        self.id=id
        self.x=x
        self.y=y

    def __str__(self):
        return (f"{self.id} {self.x} {self.y}")
class Wafer:
    def __init__(self,wid,lid,pid,ps,pos,defect_no):
        self.wid=wid
        self.lid=lid
        self.pid=pid
        self.process_seq=ps
        self.position=pos
        self.total_defect=defect_no
        self.defects=[]

    def add_defect(self,d):
        self.defects.append(d)

    def __str__(self):
        return (f"{self.wid} {self.lid} {self.pid} {self.process_seq} {self.position} {self.total_defect}")