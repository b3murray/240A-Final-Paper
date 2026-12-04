# Digitize Fig. 3d-f of Bahari et al. 2021 from a 250-dpi render of page 3:
#   pdftoppm -r 250 -f 3 -l 3 -png s41567-021-01165-8.pdf p3      (gives p3-3.png)
#   python3 digitize_fig3.py p3-3.png       -> fig3_digitized.json (CSV copies are in this folder)
# Pixel positions of the axis ticks were read by eye; x accuracy about +-0.005 uW/um^2.
import numpy as np, json, sys
from PIL import Image
from scipy import ndimage
im=np.array(Image.open(sys.argv[1]).convert('RGB')).astype(int)
s=1.03
def pts(cond,y0,y1):
    x0,x1=int(1025*s),int(1535*s); Y0,Y1=int(y0*s),int(y1*s)
    sub=im[Y0:Y1,x0:x1]; m=cond(sub[...,0],sub[...,1],sub[...,2])
    m=ndimage.binary_erosion(m,iterations=2)
    lab,n=ndimage.label(m); c=ndimage.center_of_mass(m,lab,range(1,n+1)); sz=ndimage.sum(m,lab,range(1,n+1))
    return sorted([(cx+x0,cy+Y0,z) for (cy,cx),z in zip(c,sz) if z>10])
xp=lambda X:0.7+(X/s-1133)/925
out={}
red=pts(lambda r,g,b:(r>150)&(g<110)&(b<110),210,470)
out['LL']=[(xp(x),10**(2-(y/s-208)/80.0),z) for x,y,z in red]
blue=pts(lambda r,g,b:(b>140)&(r<110)&(g<110),480,730)
out['g2']=[(xp(x),1.0+(700-y/s)/(700-505)*0.3,z) for x,y,z in blue]
gr=pts(lambda r,g,b:(g>100)&(r<90)&(b<90),740,1000)
out['fw']=[(xp(x),4+(996-y/s)/(996-733)*5,z) for x,y,z in gr]
for k,v in out.items(): print(k,len(v),[(round(a,3),round(b,3),int(c)) for a,b,c in v])
json.dump({k:[(a,b) for a,b,c in v] for k,v in out.items()},open('fig3_digitized.json','w'))
