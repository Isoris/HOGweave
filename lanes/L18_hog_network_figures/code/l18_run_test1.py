import sys, time
from l18_common import *
from l18_fig1 import *
rc()
for F in sys.argv[1:] or ["TRIM", "CTL"]:
    t=time.time(); d=load(F)
    fig,T,src,E,c=fig1_network(F,d); print(c); s,o,out=check_text(fig); print("small",s[:5],"overlaps",len(o),o[:15],"outside",out)
    save(fig,f"_test_{F}_fig1"); plt.close(fig)
    fig,counts,nt=fig1_matrix(F,d,T); s,o,out=check_text(fig); print("small",s[:5],"overlaps",len(o),o[:15],"outside",out)
    save(fig,f"_test_{F}_fig1p2"); plt.close(fig); print(round(time.time()-t))
