# orientation_sign_of_closed_loops.py: Orientation sign of the closed quark loops, per diagram.
# orientation_sign_of_closed_loops.py (2026-12-28): orientation sign of the closed quark loop with both photons and three gluons, per diagram of e40_amps (qq, qg, gq) -> axsign.txt "<ch> <diagram> <sign>".
# FeynArts writes the reversed loop with the same gamma string, transposed colour matrices and every vector vertex times -1 (charge conjugation).  An axial vertex is even under it,
# so gamma^nu G5 inserted by integrand_closed_loop_axial_coupling.wls after the photon vertex needs one more factor -1 there.  Normal vertex: -I g gamma T (matrix order = gamma order), reversed: +I.
import re
D="/path/to/workdir/detector_test/"; out=open(D+"nnlo/axsign.txt.new","w")
for ch in ("qq","qg","gq"):
    t=open(D+"as3_step0/e40_amps%s.m"%("" if ch=="qq" else "_"+ch)).read(); pos=[m.start() for m in re.finditer(r'"Amp" *->',t)]+[len(t)]; n={1:0,-1:0}
    for k in range(1,len(pos)):
        a=re.sub(r"\s+","",t[pos[k-1]:pos[k]]); st=0; found=[]
        while True:
            i=a.find("DiracTrace[",st)
            if i<0: break
            d=0; j=i+10
            while True:
                d+=(a[j]=='[')-(a[j]==']'); j+=1
                if d==0: break
            x=a[i:j]; st=j
            if x.count('SMP["e"]')!=2 or x.count("DiracGamma[LorentzIndex")!=5: continue
            sg=[]; tr=[]
            sg=[-1 if '-' not in c else 1 for c in re.findall(r'([-()\dI*/]+)\*DiracGamma\[LorentzIndex',x)]
            tr=re.findall(r'SUNTF\[\{SUNIndex\[\w+\]\},SUNFIndex\[(\w+)\],SUNFIndex\[(\w+)\]\]',x)
            assert len(sg)==5 and len(set(sg))==1 and len(tr)==3,(ch,k,sg,tr,x[:400])
            fwd=all(tr[i][1]==tr[(i+1)%3][0] for i in range(3)); rev=all(tr[i][0]==tr[(i+1)%3][1] for i in range(3))
            assert (fwd and not rev and sg[0]==1) or (rev and not fwd and sg[0]==-1),(ch,k,sg,tr)
            found.append(sg[0])
        if found:
            assert len(found)==1,(ch,k); out.write("%s %d %d\n"%(ch,k,found[0])); n[found[0]]+=1
    print(ch,"normal",n[1],"reversed",n[-1])
out.close()
