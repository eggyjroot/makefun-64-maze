# BC hybrid: slim bipartite tier + lazy segment-graph adjacency (jroot approved 2026-12-13)
import os,gc
gc.disable()
T=bytes.maketrans(b'.SE#\n',b'11100')
Z=0
SEG='''from heapq import*
def seg(C,b,p,q):
 S=C+1;M=int(b[::-1].translate(T),2);e=M<<1;w=M>>1;n=M<<S;s=M>>S;d=(M&~((e&w&~n&~s)|(n&s&~e&~w)))|1<<p|1<<q;ns=[]
 if d.bit_count()*4>M.bit_count():return
 while d:x=d&-d;ns+=[x.bit_length()-1];d^=x
 ix=dict(zip(ns,range(len(ns))));ad=[[]for k in ns]
 for a,c in zip(ns,ns[1:]):
  if a//S==c//S and 35 not in b[a:c]:
   i,j,d=ix[a],ix[c],c-a;ad[i].append((d,j));ad[j].append((d,i))
 for(u,a),(v,c)in zip(vs:=sorted((k%S,k)for k in ns),vs[1:]):
  if u==v and 35 not in b[a:c:S]:
   i,j=ix[a],ix[c];d=(c-a)//S;ad[i].append((d,j));ad[j].append((d,i))
 i,j=ix[p],ix[q];ds=[9**9]*len(ns);ds[i]=0;q=[(0,i)]
 while q:
  g,i=heappop(q)
  if g-ds[i]:continue
  if i==j:return g
  for d,x in ad[i]:
   ng=g+d
   if ng<ds[x]:ds[x]=ng;heappush(q,(ng,x))
 return-1
'''
def G(C,b,p,q):
 global Z
 if not Z:exec(SEG,Z:={'T':T})
 return Z['seg'](C,b,p,q)
def w(R,C,b,p,q):
 if R*C>999 and b.count(b'#'*12,C,C+512)>14+(not Z)*6:
  if(r:=G(C,b,p,q))is not None:return r
 return s(R,C,b,p,q)
def s(R,C,b,p,q):
 if C&1:b=b.replace(b'\n',b'#\n');p+=p//(C+1);q+=q//(C+1);C+=1
 W=C//2+1;v=W-1
 t=b.translate(T);e=t[::2];o=t[1::2]
 if len(o)<len(e):o+=b'0'
 E=int(e,2);O=int(o,2)
 f=1<<(len(e)-1-p//2);g=1<<(len(e)-1-q//2)
 a=c=E;d=h=O;x=y=0
 if p&1:
  d^=f;f=(f|(f>>1)|(f>>W)|(f<<v))&a;x=1;a^=f
  if not q&1 and f&g:return 1
  if not f:return-1
 else:a^=f
 if q&1:
  h^=g;g=(g|(g>>1)|(g>>W)|(g<<v))&c;y=1;c^=g
  if f&g:return x+1
  if not g:return-1
 else:c^=g
 while f and g:
  f=(f|(f<<1)|(f>>v)|(f<<W))&d;x+=1;d^=f
  g=(g|(g<<1)|(g>>v)|(g<<W))&h;y+=1;h^=g
  if f&g:return x+y
  f=(f|(f>>1)|(f>>W)|(f<<v))&a;x+=1;a^=f
  g=(g|(g>>1)|(g>>W)|(g<<v))&c;y+=1;c^=g
  if f&g:return x+y
  f=(f|(f<<1)|(f>>v)|(f<<W))&d;x+=1;d^=f
  g=(g|(g<<1)|(g>>v)|(g<<W))&h;y+=1;h^=g
  if f&g:return x+y
  f=(f|(f>>1)|(f>>W)|(f<<v))&a;x+=1;a^=f
  g=(g|(g>>1)|(g>>W)|(g<<v))&c;y+=1;c^=g
  if f&g:return x+y
 return-1
i=os.environ.get('MAKEFUN_INPUT_DIR','/input');o=os.environ.get('MAKEFUN_OUTPUT_DIR','/output')
n=os.listdir(i)[0];d=open(i+'/'+n,'rb').read()
z=d.find(b'\n');p=z+1;r=[]
for _ in range(int(d[:z])):
 z=d.find(b'\n',p);h=d[p:z].split();R=int(h[0]);C=int(h[1]);a=z+1;b=a+R*(C+1);y=d[a:b];p=b
 r.append(str(w(R,C,y,y.find(83),y.find(69))))
with open(o+'/'+n[:-3]+'.out','wb')as f:f.write(('\n'.join(r)+'\n').encode())
os._exit(0)
