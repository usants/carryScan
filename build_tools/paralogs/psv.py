import edlib, sys, json
def rd(f):
    L=open(f).read().split('\n'); h=L[0][1:]; s=''.join(L[1:]).upper()
    c,r=h.split(':'); a,b=r.split('-'); return c,int(a),s
def psvs(fa,fb):
    ca,sa_,A=rd(fa); cb,sb_,B=rd(fb)
    r=edlib.align(A,B,mode="NW",task="path")
    nice=edlib.getNiceAlignment(r,A,B)
    qa,qb=nice['query_aligned'],nice['target_aligned']
    ia=ib=0; out=[]; cols=[]
    for x,y in zip(qa,qb):
        cols.append((x,y,ia,ib))
        if x!='-': ia+=1
        if y!='-': ib+=1
    # indel flags
    for k,(x,y,i,j) in enumerate(cols):
        if x!=y and x!='-' and y!='-' and x in 'ACGT' and y in 'ACGT':
            # require no indel within 5 columns
            near=any(cols[m][0]=='-' or cols[m][1]=='-' for m in range(max(0,k-5),min(len(cols),k+6)))
            out.append(dict(a_pos=sa_+i,b_pos=sb_+j,a=x,b=y,near_indel=near))
    print(fa,fb,'edit',r['editDistance'],'snv psvs',len(out),file=sys.stderr)
    return dict(a_chrom=ca,b_chrom=cb,a_start=sa_,b_start=sb_,psv=out)
json.dump(dict(smn=psvs('smn1.fa','smn2.fa'),cyp=psvs('cyp21a2.fa','cyp21a1p.fa')),open('psv.json','w'))
