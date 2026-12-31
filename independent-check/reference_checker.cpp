// Independent box checker for the chart and row conditions in the paper. It
// does not read or link the author's C++ sources. Arithmetic is rectangular
// long-double intervals with
// nextafter widening and Taylor enclosures for exp/sinh/cosh/sin/cos.
#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

using R = long double;
static const R INF = std::numeric_limits<R>::infinity();
static R down(R x, int n=1) { while(n--) x=nextafterl(x,-INF); return x; }
static R up(R x, int n=1) { while(n--) x=nextafterl(x,INF); return x; }
struct I { R l,h; I():l(0),h(0){} I(R x):l(x),h(x){} I(R a,R b):l(a),h(b){} };
static I operator+(I a,I b){return {down(a.l+b.l),up(a.h+b.h)};}
static I operator-(I a,I b){return {down(a.l-b.h),up(a.h-b.l)};}
static I operator-(I a){return {-a.h,-a.l};}
static I operator*(I a,I b){R q[4]={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h}; return {down(*std::min_element(q,q+4)),up(*std::max_element(q,q+4))};}
static I operator/(I a,I b){if(b.l<=0 && b.h>=0)return {-INF,INF}; return a*I(down(1/b.h),up(1/b.l));}
static I sq(I a){if(a.l<=0 && a.h>=0)return {0,up(std::max(a.l*a.l,a.h*a.h))}; R q=a.l*a.l,r=a.h*a.h; return {down(std::min(q,r)),up(std::max(q,r))};}
// Point Taylor enclosures.  Their fixed remainders dominate the Lagrange
// remainders on the arguments used below: |x|<=7 for exp, |x|<=2 for the
// trigonometric and hyperbolic functions.
static I pexp(R x){
  // Reduce by 8 before the Taylor series, then square three times.  On the
  // reduced interval |x/8|<=7/8 the degree-30 remainder is <1e-35.
  R y=x*0.125L;I xx(y),term(1),sum(1);for(int n=1;n<=30;n++){term=term*xx/I((R)n);sum=sum+term;}
  I z=sum+I(-1e-32L,1e-32L);z=z*z;z=z*z;z=z*z;return z;
}
static I psin(R x){I xx(x),x2=xx*xx,term=xx,sum=term;for(int n=1;n<=15;n++){term=-(term*x2)/I((R)((2*n)*(2*n+1)));sum=sum+term;}return sum+I(-1e-24L,1e-24L);}
static I pcos(R x){I xx(x),x2=xx*xx,term(1),sum(1);for(int n=1;n<=15;n++){term=-(term*x2)/I((R)((2*n-1)*(2*n)));sum=sum+term;}return sum+I(-1e-24L,1e-24L);}
static I psinh(R x){I xx(x),x2=xx*xx,term=xx,sum=term;for(int n=1;n<=20;n++){term=(term*x2)/I((R)((2*n)*(2*n+1)));sum=sum+term;}return sum+I(-1e-35L,1e-35L);}
static I pcosh(R x){I xx(x),x2=xx*xx,term(1),sum(1);for(int n=1;n<=20;n++){term=(term*x2)/I((R)((2*n-1)*(2*n)));sum=sum+term;}return sum+I(-1e-35L,1e-35L);}
static R rad(I a,R c){return up(std::max(c-a.l,a.h-c),4);}
static I centerRange(I a,I p,R L,R rem){R c=(a.l+a.h)/2, d=up(L*rad(a,c)+rem,16);return p+I(-d,d);}
static I ex(I a){if(a.l==0&&a.h==0)return I(1);R c=(a.l+a.h)/2,m=up(std::max(fabsl(a.l),fabsl(a.h)),4);R L=up(pexp(m).h,4);return centerRange(a,pexp(c),L,1e-32L);}
static I sh(I a){if(a.l==0&&a.h==0)return I(0);R c=(a.l+a.h)/2,m=up(std::max(fabsl(a.l),fabsl(a.h)),4);R L=up(pcosh(m).h,4);return centerRange(a,psinh(c),L,1e-35L);}
static I ch(I a){if(a.l==0&&a.h==0)return I(1);R c=(a.l+a.h)/2,m=up(std::max(fabsl(a.l),fabsl(a.h)),4);R L=up(psinh(m).h,4);I z=centerRange(a,pcosh(c),L,1e-35L);if(a.l<=0&&a.h>=0)z.l=std::max(z.l,1.0L);return z;}
static I sinI(I a){if(a.l==0&&a.h==0)return I(0);I z=centerRange(a,psin((a.l+a.h)/2),1.0L,1e-24L);z.l=std::max(z.l,-1.0L);z.h=std::min(z.h,1.0L);return z;}
static I cosI(I a){if(a.l==0&&a.h==0)return I(1);I z=centerRange(a,pcos((a.l+a.h)/2),1.0L,1e-24L);z.l=std::max(z.l,-1.0L);z.h=std::min(z.h,1.0L);return z;}
static bool has(I a,R x){return a.l<=x && x<=a.h;}
static bool has0(I a){return a.l<=0 && a.h>=0;}
static bool neg(I a){return a.h<0;}
struct C { I r,i; C():r(0),i(0){} C(I a,I b):r(a),i(b){} C(I a):r(a),i(0){} C(R a):r(a),i(0){} };
static C operator+(C a,C b){return {a.r+b.r,a.i+b.i};}
static C operator-(C a,C b){return {a.r-b.r,a.i-b.i};}
static C operator-(C a){return {-a.r,-a.i};}
static C operator*(C a,C b){return {a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r};}
static C operator/(C a,C b){I d=sq(b.r)+sq(b.i); return {(a.r*b.r+a.i*b.i)/d,(a.i*b.r-a.r*b.i)/d};}
static C expC(C z){I e=ex(z.r); return {e*cosI(z.i),e*sinI(z.i)};}
static C sinhC(C z){return {sh(z.r)*cosI(z.i),ch(z.r)*sinI(z.i)};}
static C coshC(C z){return {ch(z.r)*cosI(z.i),sh(z.r)*sinI(z.i)};}
static I abs2(C z){return sq(z.r)+sq(z.i);}
struct M { C a,b,c,d; };
static M ident(){return {C(1),C(0),C(0),C(1)};}
static M mul(M x,M y){return {x.a*y.a+x.b*y.c,x.a*y.b+x.b*y.d,x.c*y.a+x.d*y.c,x.c*y.b+x.d*y.d};}
static M inv(M x){return {x.d,-x.b,-x.c,x.a};}
static I normN(M w,I x6,I mu){I t2=ex(I(2)*x6)/mu; return abs2(w.a)+abs2(w.d)+t2*abs2(w.b)+abs2(w.c)/t2;}
static bool SKIP_D0=false;
static bool nontriv(M w){
  if(!has0(w.b.r)||!has0(w.b.i)||!has0(w.c.r)||!has0(w.c.i))return true;
  bool aplus=has(w.a.r,1)&&has0(w.a.i), aminus=has(w.a.r,-1)&&has0(w.a.i);
  bool dplus=has(w.d.r,1)&&has0(w.d.i), dminus=has(w.d.r,-1)&&has0(w.d.i);
  return !(aplus&&dplus) && !(aminus&&dminus);
}
struct Box { std::array<I,7> x; int id=-1; };
struct Reg { std::string name; int B,ft,gt,gs; };
struct Gens { M f,F,g,G; };
static Gens gens(const Box& b,const Reg& r){
  I x6=b.x[6]; M f,g;
  if(r.B){
    C z(b.x[0],b.x[1]); C a=coshC(z),s=sinhC(z); M half{a,s,s,a};
    C zz(b.x[2],b.x[3]); C bb,uv;
    if(!r.gt){bb=coshC(zz); uv=sinhC(zz); C p=expC(C(b.x[4],b.x[5])); g={bb,uv/p,uv*p,bb};}
    else {bb=C(b.x[2],b.x[3]); C p=expC(C(b.x[4],b.x[5])); g={bb,(bb*bb-C(1))/p,p,bb};}
    return {mul(half,half),inv(half),g,inv(g)};
  }
  C z(b.x[0],b.x[1]); C a,s;
  if(!r.ft){a=coshC(z);s=sinhC(z); I e=ex(x6); f={a,C(e)*s,C(1)/C(e)*s,a};}
  else {a=C(b.x[0],b.x[1]); I e=ex(x6); f={a,C(e), (a*a-C(1))/C(e),a};}
  C zz(b.x[2],b.x[3]); C bb,q;
  if(!r.gt){bb=coshC(zz);q=sinhC(zz);C e=expC(C(b.x[4],b.x[5]));g={bb,q/e,q*e,bb};}
  else {bb=C(b.x[2],b.x[3]);C e=expC(C(b.x[4],b.x[5]));g={bb,(bb*bb-C(1))/e,e,bb};}
  return {f,inv(f),g,inv(g)};
}
static M wordM(const std::string& w,const Gens& g){M m=ident();for(char c:w)m=mul(m,c=='f'?g.f:c=='F'?g.F:c=='g'?g.g:g.G);return m;}
struct P { R r,i; P(R a=0,R b=0):r(a),i(b){} };
static P operator+(P a,P b){return {a.r+b.r,a.i+b.i};} static P operator-(P a,P b){return {a.r-b.r,a.i-b.i};}
static P operator*(P a,P b){return {a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r};} static P operator/(P a,P b){R q=b.r*b.r+b.i*b.i;return {(a.r*b.r+a.i*b.i)/q,(a.i*b.r-a.r*b.i)/q};}
struct PM {P a,b,c,d;};
static PM pmul(PM x,PM y){return {x.a*y.a+x.b*y.c,x.a*y.b+x.b*y.d,x.c*y.a+x.d*y.c,x.c*y.b+x.d*y.d};}
static PM pinv(PM x){return {x.d,P(-x.b.r,-x.b.i),P(-x.c.r,-x.c.i),x.a};}
static R pN(PM w,R x6){R t2=expl(2*x6);auto a=[](P z){return z.r*z.r+z.i*z.i;};return a(w.a)+a(w.d)+t2*a(w.b)+a(w.c)/t2;}
static PM pointWordG(char c, const Box& b,const Reg& r){
  R x0=(b.x[0].l+b.x[0].h)/2,x1=(b.x[1].l+b.x[1].h)/2,x2=(b.x[2].l+b.x[2].h)/2,x3=(b.x[3].l+b.x[3].h)/2,x4=(b.x[4].l+b.x[4].h)/2,x5=(b.x[5].l+b.x[5].h)/2,x6=(b.x[6].l+b.x[6].h)/2;
  auto Cx=[](P z){return P(coshl(z.r)*cosl(z.i),sinhl(z.r)*sinl(z.i));};
  auto Sx=[](P z){return P(sinhl(z.r)*cosl(z.i),coshl(z.r)*sinl(z.i));};
  PM ff,gg;
  if(r.B){P z(x0,x1),a=Cx(z),s=Sx(z);PM half{a,s,s,a};P v(x2,x3),bb,q;if(!r.gt){bb=Cx(v);q=Sx(v);P e(expl(x4)*cosl(x5),expl(x4)*sinl(x5));gg={bb,q/e,q*e,bb};}else{bb=P(x2,x3);P e(expl(x4)*cosl(x5),expl(x4)*sinl(x5));gg={bb,(bb*bb-P(1))/e,e,bb};} PM base=c=='f'||c=='F'?pmul(half,half):gg; if(c=='F'||c=='G')return pinv(base);return base;}
  P z(x0,x1),a,s; if(!r.ft){a=Cx(z);s=Sx(z);R e=expl(x6);ff={a,P(e*s.r,e*s.i),P(s.r/e,s.i/e),a};}else{a=P(x0,x1);R e=expl(x6);ff={a,P(e), (a*a-P(1))/P(e),a};}
  P v(x2,x3),bb,q;if(!r.gt){bb=Cx(v);q=Sx(v);P e(expl(x4)*cosl(x5),expl(x4)*sinl(x5));gg={bb,q/e,q*e,bb};}else{bb=P(x2,x3);P e(expl(x4)*cosl(x5),expl(x4)*sinl(x5));gg={bb,(bb*bb-P(1))/e,e,bb};}
  PM base=c=='f'||c=='F'?ff:gg; if(c=='F'||c=='G')return pinv(base);return base;
}
static bool rowsKill(const Box& b,const Reg& r,std::string& why){
  Gens g=gens(b,r); I nf,ng;
  // Enclose the exact decimal cutoffs, rather than treating their nearest
  // long-double literals as exact reals.
  I cutoff(down(0.775L,2),up(0.775L,2)),low(down(0.104L,2),up(0.104L,2));
  if(!r.B){nf=normN(g.f,I(0),I(1));ng=normN(g.g,I(0),I(1));
    if(!SKIP_D0 && neg(I(2)*ch(cutoff)-nf)){why="D0";return true;}
    if(neg(nf-I(2)*ch(low))){why="D1";return true;}
    if(neg(nf-ng)){why="D2";return true;} if(neg(ng-nf)){why="D3";return true;}
    if(neg(abs2(g.f.b)-abs2(g.f.c))){why="D4";return true;}
    if(neg(abs2(g.g.c)-abs2(g.g.b))){why="D5";return true;}
    if(!r.ft&&!r.gt){I d=I(r.gs)*b.x[3]-b.x[1];if(neg(d)){why="D6";return true;}}
    if(r.ft&&r.gt){I d=b.x[0]-b.x[2];if(neg(d)){why="D6";return true;}}
  } else {M Fhalf=inv(g.F); // g.F is inverse of half-generator
    M f2=g.f; nf=normN(f2,I(0),I(1)); ng=normN(g.g,I(0),I(1));
    if(!SKIP_D0 && neg(I(2)*ch(cutoff)-nf)){why="D0";return true;}
    if(neg(nf-I(2)*ch(low))){why="D1";return true;}
    if(neg(nf-ng)){why="D2";return true;}
    if(neg(abs2(g.g.c)-abs2(g.g.b))){why="D5";return true;}
    M half=Fhalf, ih=inv(half), gp=ident(), ngp=ident();
    for(int k=1;k<=8;k++){gp=mul(gp,g.g);if(neg(normN(mul(mul(ih,gp),half),I(0),I(1))-nf)){why="H+"+std::to_string(k);return true;}if(neg(normN(mul(mul(half,gp),ih),I(0),I(1))-nf)){why="H-"+std::to_string(k);return true;}if(k>=2 && neg(normN(gp,I(0),I(1))-ng)){why="G"+std::to_string(k);return true;}}
  }
  return false;
}
static std::vector<std::pair<R,std::string>> pointCandidates(const Box& b,const Reg& r,int maxlen){
  PM G[4];for(char c:std::string("fFgG"))G[(c=='f'?0:c=='F'?1:c=='g'?2:3)]=pointWordG(c,b,r);
  R x6=(b.x[6].l+b.x[6].h)/2; R nf;
  if(r.B){PM f=pointWordG('f',b,r); nf=pN(f,0);} else nf=pN(pointWordG('f',b,r),0);
  std::vector<std::pair<R,std::string>> out;
  std::function<void(std::string,PM,int)> dfs=[&](std::string w,PM m,int last){
    if((int)w.size()>=maxlen)return;
    for(int j=0;j<4;j++){
      if(last>=0 && ((last^1)==j))continue;
      char c="fFgG"[j]; PM n=pmul(m,G[j]); std::string nw=w+c; R nn=pN(n,0);
      if(nn<nf-1e-12L)out.push_back({nn-nf,nw});
      dfs(nw,n,j);
    }
  };
  dfs("",PM{P(1),P(0),P(0),P(1)},-1);
  std::sort(out.begin(),out.end(),[](auto&a,auto&b){return a.first<b.first;});
  if(out.size()>32)out.resize(32); return out;
}
static bool kill(const Box& b,const Reg& r,int maxlen,std::string& why){
  if(rowsKill(b,r,why))return true;
  if(r.B)return false;
  R width=0;for(auto x:b.x)width=std::max(width,x.h-x.l);
  int useLen=maxlen;
  if(width<0.02L)useLen=std::max(useLen,maxlen+2);
  if(width<0.002L)useLen=std::max(useLen,maxlen+4);
  if(width<0.0002L)useLen=std::max(useLen,maxlen+6);
  useLen=std::min(useLen,12);
  auto cand=pointCandidates(b,r,useLen);
  Gens g=gens(b,r);I nf=normN(g.f,I(0),I(1));
  for(auto& q:cand){M w=wordM(q.second,g);if(!nontriv(w))continue;I row=normN(w,I(0),I(1))-nf;if(neg(row)){why="W:"+q.second;return true;}}
  (void)width;return false;
}
static Box parseBox(const std::string& line){Box b;std::vector<std::string> t;size_t p=0;while(p<line.size()){while(p<line.size()&&isspace((unsigned char)line[p]))p++;size_t q=p;while(q<line.size()&&!isspace((unsigned char)line[q]))q++;if(q>p)t.push_back(line.substr(p,q-p));p=q;}b.id=atoi(t.at(1).c_str());for(int j=0;j<7;j++){R l=strtold(t.at(2+2*j).c_str(),nullptr),h=strtold(t.at(3+2*j).c_str(),nullptr);b.x[j]=I(l,h);}return b;}
static void saveNext(const std::string& p,int n){std::string t=p+".tmp";{std::ofstream f(t);f<<n<<"\n";}std::rename(t.c_str(),p.c_str());}
static int searchList(const std::string& regname,const std::string& path,int maxlen,R tol,long long nodecap,const std::string& outpath){
  std::ifstream in(path);if(!in){std::cerr<<"cannot open "<<path<<"\n";return 2;}std::vector<Box> roots;std::string line;while(std::getline(in,line))if(line.rfind("BOX ",0)==0)roots.push_back(parseBox(line));
  std::ifstream ck(outpath+".ckpt");int start=0;if(ck)ck>>start;std::ofstream out(outpath,std::ios::app);Reg r; if(regname=="A1")r={regname,0,0,0,1};else if(regname=="A2")r={regname,0,0,0,-1};else if(regname=="A3")r={regname,0,1,0,1};else if(regname=="A4")r={regname,0,1,0,-1};else if(regname=="A5")r={regname,0,1,1,1};else if(regname=="B1")r={regname,1,0,0,1};else if(regname=="B2")r={regname,1,0,0,-1};else r={regname,1,0,1,1};
  long long total=0,kills=0,surv=0,stuck=0,stuckBoxes=0;
  for(int ri=start;ri<(int)roots.size();ri++){
    std::vector<Box> stack{roots[ri]},unresolved;
    long long nodes=0; bool cap=false;
    while(!stack.empty()){
      if(nodes>=nodecap){
        cap=true;stuck++;
        while(!stack.empty()){unresolved.push_back(stack.back());stack.pop_back();}
        break;
      }
      Box b=stack.back(); stack.pop_back(); nodes++; total++;
      std::string why;
      if(kill(b,r,maxlen,why)){kills++;continue;}
      R w=0; int dim=0;
      for(int j=0;j<7;j++){R z=b.x[j].h-b.x[j].l;if(z>w){w=z;dim=j;}}
      if(w<=tol){
        surv++;out<<"SURV "<<regname<<" "<<roots[ri].id<<" "<<std::hexfloat;
        for(auto x:b.x)out<<" "<<x.l<<" "<<x.h;
        out<<std::defaultfloat<<"\n";continue;
      }
      R mid=(b.x[dim].l+b.x[dim].h)/2; Box a=b,c=b;
      a.x[dim].h=mid;c.x[dim].l=mid;stack.push_back(c);stack.push_back(a);
    }
    out<<"ROOT "<<roots[ri].id<<" nodes "<<nodes<<(cap?" STUCK":" COMPLETE")<<"\n";
    if(cap){
      stuckBoxes+=(long long)unresolved.size();
      out<<"FRONTIER "<<regname<<" "<<roots[ri].id<<" boxes "<<unresolved.size()<<"\n";
      for(const Box& b:unresolved){
        out<<"STUCKBOX "<<regname<<" "<<roots[ri].id<<" "<<std::hexfloat;
        for(auto x:b.x)out<<" "<<x.l<<" "<<x.h;
        out<<std::defaultfloat<<"\n";
      }
    }
    out.flush();saveNext(outpath+".ckpt",ri+1);
  }
  out.flush();saveNext(outpath+".ckpt",roots.size());
  std::cout<<regname<<" roots "<<roots.size()<<" visited "<<total<<" killed "<<kills<<" survivors "<<surv<<" stuck "<<stuck<<" stuck_frontier_boxes "<<stuckBoxes<<"\n";return 0;
}
int main(int argc,char**argv){
  if(argc>=2 && std::string(argv[1])=="control-weeks"){
    Box b;R x[7]={0.292297372L,1.247686490L,0.292305767L,1.247689247L,0.262650090L,1.331349317L,0.262660936L};for(int j=0;j<7;j++)b.x[j]=I(x[j]-2e-5L,x[j]+2e-5L);Reg r={"A1",0,0,0,1};std::string why;bool k=kill(b,r,12,why);std::cout<<"weeks-box-survives "<<(!k)<<" ("<<(k?why:"none")<<")\n";return k?1:0;
  }
  if(argc>=2 && std::string(argv[1])=="control-d0"){
    Box b;R x[7]={0.3875L,0.4L,0.3875L,0.4L,0.8L,0.0L,0.8L};for(int j=0;j<7;j++)b.x[j]=I(x[j]-1e-8L,x[j]+1e-8L);Reg r={"A1",0,0,0,1};std::string truewhy;SKIP_D0=false;bool correct=kill(b,r,12,truewhy);SKIP_D0=true;std::string pertwhy;bool perturbed=kill(b,r,12,pertwhy);SKIP_D0=false;
    std::cout<<"excluded-box-by-D0 "<<(correct&&truewhy=="D0")<<"; perturbed-D0-keeps-box "<<(!perturbed)<<" (other-row="<<(perturbed?pertwhy:"none")<<")\n";return (correct&&truewhy=="D0"&&!perturbed)?0:1;
  }
  if(argc!=7){std::cerr<<"usage: checker REGION input.fr maxword tolerance nodecap output\n";return 2;}
  return searchList(argv[1],argv[2],atoi(argv[3]),strtold(argv[4],nullptr),atoll(argv[5]),argv[6]);
}
