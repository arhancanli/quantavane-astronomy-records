"""The line index of the frozen rule: mean flux in the line window over a straight line through two side windows, minus 1. Wavelengths in nm."""
import numpy as np
STAR='5589261737965864832'; W=np.arange(336,1021,2.)
HA=((648,668),(610,632),(676,700)); shift=lambda d: tuple((a+d,b+d) for a,b in HA)
PLACES={'H alpha':HA,'H beta':((478,494),(458,470),(520,540)),'no line, 570 nm':shift(-88),'no line, 720 nm':shift(62),'no line, 788 nm':shift(130)}
def index(f,c,a,b):
    m=lambda r: (W>=r[0])&(W<=r[1]); x=W[m(c)]; xa,xb=np.mean(a),np.mean(b); fa,fb=f[m(a)].mean(),f[m(b)].mean(); return float(np.mean(f[m(c)]/(fa+(fb-fa)*(x-xa)/(xb-xa)))-1)
