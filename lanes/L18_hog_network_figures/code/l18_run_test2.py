import sys, time
from l18_common import *
from l18_fig2 import *
rc()
for F in sys.argv[1:] or ["TRIM", "CTL"]:
    t=time.time(); d=load(F); S=seq_table(F,d); E=edge_sets(d)
    print(F, len(S), S.status.value_counts().to_dict()); print(S.subset.value_counts().head(8).to_dict())
    fig,c=matrix_page(F,S,E,f"{F}: all sequence pairs","sub","subset",0.025,fam_page=True); print(c)
    s,o,out=check_text(fig); print("small",s[:5],"ov",len(o),o[:10],"out",out); save(fig,f"_test_{F}_fig2p1"); plt.close(fig)
    st=d["st"]; p1=[r.subset_id for _,r in st.iterrows() if str(r.priority).startswith("1")]
    big=[x for x in p1 if (S.subset==x).sum()>MAXN_NODELINK]; small=[x for x in p1 if x not in big]
    print("big",big,"small",small)
    Sb=S[S.subset==big[0]]
    fig,c=matrix_page(F,Sb,E,"t","s","revised_group",0.04); print(c); s,o,out=check_text(fig); print("ov",o[:10],out); save(fig,f"_test_{F}_fig2big"); plt.close(fig)
    pages=nodelink_pages(F,S,E,small)
    for i,(fig,rows,pc) in enumerate(pages):
        s,o,out=check_text(fig); print(i,pc,"ov",o[:10],out); save(fig,f"_test_{F}_fig2nl{i+1}"); plt.close(fig)
    print(round(time.time()-t))
