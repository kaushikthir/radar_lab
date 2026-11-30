import xml.etree.ElementTree as ET, numpy as np, sys
ns={'c':'http://www.collada.org/2005/11/COLLADASchema'}
def load(path):
    r=ET.parse(path).getroot()
    geo={}
    for g in r.iterfind('.//c:library_geometries/c:geometry',ns):
        m=g.find('c:mesh',ns); src={}
        for s in m.iterfind('c:source',ns):
            fa=s.find('c:float_array',ns); src['#'+s.get('id')]=np.array(fa.text.split(),float).reshape(-1,3) if fa is not None and fa.text else None
        vert={}
        for v in m.iterfind('c:vertices',ns):
            vert['#'+v.get('id')]=src[v.find("c:input[@semantic='POSITION']",ns).get('source')]
        tris=[]
        for t in m.iterfind('c:triangles',ns):
            ins=t.findall('c:input',ns); stride=max(int(i.get('offset'))for i in ins)+1
            vin=[i for i in ins if i.get('semantic')=='VERTEX'][0]
            P=vert[vin.get('source')]; idx=np.array(t.find('c:p',ns).text.split(),int).reshape(-1,stride)[:,int(vin.get('offset'))]
            tris.append(P[idx.reshape(-1,3)])
        geo['#'+g.get('id')]=np.concatenate(tris) if tris else np.zeros((0,3,3))
    out=[]
    def walk(node,M):
        mt=node.find('c:matrix',ns)
        if mt is not None: M=M@np.array(mt.text.split(),float).reshape(4,4)
        for ig in node.findall('c:instance_geometry',ns):
            T=geo[ig.get('url')]; H=np.c_[T.reshape(-1,3),np.ones(len(T)*3)]@M.T
            out.append((node.get('name'),H[:,:3].reshape(-1,3,3)))
        for ch in node.findall('c:node',ns): walk(ch,M)
    for n in r.find('.//c:library_visual_scenes/c:visual_scene',ns).findall('c:node',ns): walk(n,np.eye(4))
    return out
if __name__=='__main__':
    parts=load(sys.argv[1])
    for n,T in parts:
        P=T.reshape(-1,3); print(n,len(T),P.min(0).round(2),P.max(0).round(2))
    np.save(sys.argv[2],np.concatenate([T for _,T in parts]))
