#include "models.hpp"
#include <chrono>
#include <cfenv>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <future>
#include <iomanip>
#include <iostream>
#include <map>
#include <optional>
#include <sstream>
#include <string>

using Word=std::vector<int>;
using Clock=std::chrono::steady_clock;
static_assert(std::numeric_limits<D>::is_iec559 && sizeof(D)==8 && sizeof(float)==4);
constexpr D cutoff=0.7745, lower=0.104;
constexpr D pi2=0x1.921fb54442d19p+0;

Region region(std::string name) {
    if(name=="A1") return {false,false,false,1};
    if(name=="A2") return {false,false,false,-1};
    if(name=="A3") return {false,true,false,1};
    if(name=="A4") return {false,true,false,-1};
    if(name=="A5") return {false,true,true,1};
    if(name=="B1") return {true,false,false,1};
    if(name=="B2") return {true,false,false,-1};
    if(name=="B3") return {true,false,true,1};
    throw std::runtime_error("unknown region");
}

// Outer envelope for 0.104 <= m <= 0.775, derived in envelope.py from the
// displacement identity, norm bound, and the 0.03 bound in Case B.
Box envelope(Region r) {
    Box b{{{0,0.38750000000001},{0.39999999999999,pi2},{0,0.38750000000001},
           {0.39999999999999,pi2},{0,0.8955602108454},{-pi2,pi2},{0,0.8955602108454}}};
    if(r.sign<0) b[3]={-pi2,-0.39999999999999};
    if(r.B) { b[0]={0.02599999999999,0.19375000000001}; b[1]={0,pi2*0.5}; b[6]={0,0}; }
    if(r.ft) {
        b[0]={0.9210609940028,1.0760222939353};
        b[1]={0,0.15470448174198}; b[6]={-2.95606093434723,0.38750000000001};
    }
    if(r.gt) {
        b[2]={0.9210609940028,1.0760222939353}; b[3]={-0.15470448174198,0.15470448174198};
        b[4]={r.B?-3.50655789732004:-2.95606093434723,0.38750000000001};
    }
    return b;
}
bool contains(const Box& a,const Box& b) {
    for(int j=0;j<7;++j) if(a[j][0]>b[j][0] || a[j][1]<b[j][1]) return false;
    return true;
}
void print_box(std::ostream& out,const Box& b) {
    out << std::hexfloat;
    for(auto x:b) out << ' ' << x[0] << ' ' << x[1];
    out << std::defaultfloat;
}
Word invert(const Word& a) {
    Word w;
    for(auto i=a.rbegin();i!=a.rend();++i) w.push_back(*i^1);
    return w;
}
Word reduced(const Word& a) {
    Word w;
    for(int i:a) {
        if(!w.empty() && w.back()==(i^1)) w.pop_back();
        else w.push_back(i);
    }
    return w;
}
Word commutator(Word w,const Word& a) {
    Word w_inv=invert(w),a_inv=invert(a);
    w.insert(w.end(),a.begin(),a.end());
    w.insert(w.end(),w_inv.begin(),w_inv.end());
    w.insert(w.end(),a_inv.begin(),a_inv.end());
    return reduced(w);
}
std::optional<Word> group_word(const Word& input,Region r) {
    Word w=reduced(input);
    if(!r.B) return w;
    Word out;
    for(size_t i=0;i<w.size();++i) {
        if(w[i]>=2) { out.push_back(w[i]); continue; }
        if(i+1==w.size() || w[i+1]!=w[i]) return {};
        out.push_back(w[i++]);
    }
    return out;
}
bool never_identity(const Word& w) {
    size_t i=0,j=w.size();
    while(j>i+1 && w[i]==(w[j-1]^1)) { ++i; --j; }
    if(i==j) return false;
    std::vector<int> s;
    const auto exponent=[](int a) { return a%2?-1:1; };
    for(size_t k=i;k<j;) {
        size_t l=k+1;
        while(l<j && w[k]==w[l]) ++l;
        s.push_back(exponent(w[k])*int(l-k));
        k=l;
    }
    if(s.size()>1 && w[i]/2==w[j-1]/2) { s[0]+=s.back(); s.pop_back(); }
    if(s.size()<=2) return true;
    if(s.size()!=4) return false;
    int a=s[0], b=s[1], c=s[2], d=s[3];
    return (a==-c && std::abs(b)==std::abs(d)) ||
           (b==-d && std::abs(a)==std::abs(c)) || (a==c && b==d);
}
// If x and y do not commute, neither does x with a conjugate of
// x^n by y^m, for nonzero m,n. Otherwise y^m preserves Fix(x),
// implying y commutes with x. Left/right x-powers preserve the test.
bool algebraically_noncommuting(const Word& w,int x) {
    size_t i=0,j=w.size();
    while(i<j && w[i]/2==x/2) ++i;
    while(j>i && w[j-1]/2==x/2) --j;
    if(i==j) return false;
    size_t mid=i;
    while(mid<j && w[mid]/2!=x/2) ++mid;
    if(mid==j) return true;
    size_t end=mid;
    while(end<j && w[end]/2==x/2) ++end;
    if(end==j || mid-i!=j-end) return false;
    for(size_t k=0;k<j-end;++k) if(w[i+k]!=(w[j-1-k]^1)) return false;
    return true;
}

Word primitive(const Word& w) {
    // Separate the cyclic core from its conjugating prefix. A literal
    // period of the full reduced string can miss a conjugate of a power.
    size_t i=0,j=w.size();
    while(j>i+1 && w[i]==(w[j-1]^1)) { ++i; --j; }
    size_t n=j-i;
    for(size_t period=1;period*2<=n;++period) {
        if(n%period) continue;
        size_t k=period;
        while(k<n && w[i+k]==w[i+k%period]) ++k;
        if(k!=n) continue;
        Word root(w.begin(),w.begin()+i+period);
        root.insert(root.end(),w.begin()+j,w.end());
        return root;
    }
    return w;
}
bool excludes_zero(Ball a) {
    return std::isfinite(a.re) && std::isfinite(a.im) && std::isfinite(a.err) &&
           (std::abs(a.re)>a.err || std::abs(a.im)>a.err);
}

struct Row { char type; int index; D mu; int component; D weight; };
using Rows=std::vector<Row>;
struct Face { int j,sign; D bound,parent_radius; Rows rows; };
struct Evaluation {
    const Box& box;
    const Region r;
    Context c;
    std::array<Model,4> l;
    std::map<Word,Model> cache;
    std::optional<Poly> cached_f,cached_g;
    D model_origin, threshold;
    bool short_nonidentity=false;
    Evaluation(const Box& b,Region reg,D origin,D cut):box(b),r(reg),c(b),l(letters(c,reg)),model_origin(origin),threshold(cut) {}
    const Model& get(const Word& w) {
        if(w.size()==1) return l[w[0]];
        auto found=cache.find(w);
        if(found!=cache.end()) return found->second;
        if(w.empty()) { Model id; id.p[0]={Ball(1),{},{},Ball(1)}; id.bound_parts(c); return cache.emplace(w,id).first->second; }
        Word pre(w.begin(),w.end()-1);
        return cache.emplace(w,multiply(get(pre),l[w.back()],c)).first->second;
    }
    const Poly& norm_f() {
        if(!cached_f) cached_f.emplace(displacement(r.B?get({0,0}):l[0],c,1));
        return *cached_f;
    }
    const Poly& norm_g() {
        if(!cached_g) cached_g.emplace(displacement(l[2],c,1));
        return *cached_g;
    }
    Ball linear_entry_range(const Model& m,int j,Ball a,int k=0,Ball b={}) {
        auto term=[&](int degree) { return a*m.p[degree][j]+b*m.p[degree][k]; };
        Ball val=term(0);
        D rem=times(add(a.size(),b.size()),add(m.tail.unit,m.tail.nonunit));
        for(int i=0;i<3;++i) rem=add(rem,times(term(1+i).size(),c.radius[i]));
        for(int i=0;i<6;++i) {
            D radius=times(c.radius[left_var[i]],c.radius[right_var[i]]);
            rem=add(rem,times(term(4+i).size(),radius));
        }
        val.err=add(val.err,rem);
        return val;
    }
    Ball entry_range(const Model& m,int j) { return linear_entry_range(m,j,Ball(1)); }
    bool nonid(const Word& w) {
        if(w.empty()) return false;
        const Model& m=get(w);
        if(excludes_zero(entry_range(m,1)) || excludes_zero(entry_range(m,2)) ||
           excludes_zero(linear_entry_range(m,0,Ball(1),3,Ball(-1)))) return true;
        Ball a=entry_range(m,0),d=entry_range(m,3);
        return (excludes_zero(a-Ball(1)) || excludes_zero(d-Ball(1))) &&
               (excludes_zero(a+Ball(1)) || excludes_zero(d+Ball(1)));
    }
    bool noncomm(const Word& w,const Word& as_group,int i) {
        if(never_identity(commutator(as_group,{i})) || algebraically_noncommuting(as_group,i)) return true;
        const Model& m=get(w);
        const Model& a=l[i];
        if(excludes_zero(linear_entry_range(m,0,Ball(1),3,Ball(-1)))) return true;
        if(i==0 && !r.ft) {
            Ball q=exp_ball(Ball(c.c[6])*Ball(2));
            return excludes_zero(linear_entry_range(m,1,Ball(1),2,-q));
        }
        return excludes_zero(entry_range(m,1)*entry_range(a,2)-entry_range(m,2)*entry_range(a,1));
    }
    D trace_discriminant_sq_upper(int j) {
        // |(x+iy)^2-1|^2 = (x^2-1)^2 + 2(x^2+1)y^2 + y^4.
        // For each fixed y, convexity in x^2 reduces the maximum to
        // an endpoint. Every term is nondecreasing in y^2.
        D y=std::max(std::abs(box[j+1][0]),std::abs(box[j+1][1]));
        Ball y2=Ball(y)*Ball(y);
        auto at=[&](D x) {
            Ball x2=Ball(x)*Ball(x);
            Ball d=x2-Ball(1);
            return hi(d*d+(x2+Ball(1))*Ball(2)*y2+y2*y2);
        };
        D largest=std::max(at(box[j][0]),at(box[j][1]));
        return box[j][0]<=0 && box[j][1]>=0?std::max(largest,at(0)):largest;
    }
    bool permitted_shift(D mu) {
        if(mu==1) return true;
        if(mu>1) {
            if(r.B) return false;
            Ball s=exp_ball(Ball(box[6][0])*Ball(4));
            if(!r.ft) return lo(s)>=mu;
            return lo(s)>=times(mu,trace_discriminant_sq_upper(0));
        }
        Ball s=exp_ball(Ball(box[4][0])*Ball(-4));
        if(!r.gt) return hi(s)<=mu;
        return times(hi(s),trace_discriminant_sq_upper(2))<=mu;
    }
    static Ball cutoff_norm(D d) {
        Ball x(d,0,times(d,roundoff));
        return exp_ball(x)+exp_ball(-x)-Ball(2);
    }
    bool row(const Row& row,const std::vector<Word>& words,Poly& out) {
        out={};
        if(row.type=='D') {
            switch(row.index) {
                case 0: { static const Ball cap=cutoff_norm(threshold); out[0]=cap; } accumulate(out,norm_f(),Ball(-1)); return true;
                case 1: { static const Ball low=cutoff_norm(lower); out=norm_f(); out[0]=out[0]-low; } return true;
                case 2: out=norm_f(); accumulate(out,norm_g(),Ball(-1)); return true;
                case 3: if(r.B) return false; out=norm_g(); accumulate(out,norm_f(),Ball(-1)); return true;
                case 4:
                case 5: {
                    bool f=row.index==4;
                    if(f?!r.ft:!r.gt) return false;
                    const Model& m=l[f?0:2];
                    out=norm_square(scale_exp(entry(m,f?1:2,c),Ball(1),f?c.h[6]:-c.h[6]));
                    accumulate(out,norm_square(scale_exp(entry(m,f?2:1,c),Ball(1),f?-c.h[6]:c.h[6])),Ball(-1));
                    return true;
                }
                case 6:
                    if(r.B || r.ft!=r.gt) return false;
                    if(r.ft) {
                        out[0]=Ball(c.c[0])-Ball(c.c[2]); out[1]=Ball(c.h[0]); out[3]=Ball(-c.h[2]);
                    } else {
                        out[0]=Ball(r.sign*c.c[3])-Ball(c.c[1]); out[2]=Ball(-c.h[1]); out[4]=Ball(r.sign*c.h[3]);
                    }
                    return true;
                default: return false;
            }
        }
        Word w=reduced(words.at(row.index));
        if(row.type=='G' || row.type=='H') {
            if(!r.B || w.empty()) return false;
            size_t i=0,j=w.size();
            if(row.type=='H') {
                if(j<3 || w[0]>1 || w[j-1]!=(w[0]^1)) return false;
                ++i; --j;
            }
            if(w[i]<2 || !std::all_of(w.begin()+i,w.begin()+j,[&](int a){return a==w[i];})) return false;
            out=displacement(get(w),c,1);
            accumulate(out,row.type=='G'?norm_g():norm_f(),Ball(-1));
            return true;
        }
        const auto group=group_word(w,r);
        if(!group || group->empty()) return false;
        if(row.type=='W') {
            if(!permitted_shift(row.mu)) return false;
            Word p=primitive(w);
            if(!group_word(p,r)) p=w;
            if(r.B || row.mu<1) {
                if(!noncomm(p,*group_word(p,r),2)) return false;
            } else if(row.mu>1) {
                if(!noncomm(p,*group_word(p,r),0)) return false;
            } else if(!never_identity(*group) && !nonid(p)) return false;
            out=displacement(get(w),c,row.mu);
            accumulate(out,norm_f(),Ball(-1));
            return true;
        }
        if(row.type=='E') {
            Poly shortness=displacement(get(w),c,1);
            accumulate(shortness,norm_f(),Ball(-1));
            if(!(sup(shortness)<0)) return false;
            if(r.B) w=commutator(w,{2});
            // In case A a short word must be the identity. In case B a
            // word moving p less than m must commute with g. A strict
            // exclusion of both lifts of the relevant identity suffices.
            if(nonid(w)) {
                short_nonidentity=true;
                return true;
            }
            const Model& m=get(w);
            int k=row.component/4;
            int sign=row.component%2?1:-1;
            int expected=1;
            if(!r.B){
                Ball a=entry_range(m,0);
                if(excludes_zero(a+Ball(1))) expected=1;
                else if(excludes_zero(a-Ball(1))) expected=-1;
                else return false;
            }
            Series z=entry(m,k,c);
            if(k==1 || k==2) {
                Ball v=exp_ball(Ball(c.c[6])-Ball(model_origin));
                if(k==2) v=exp_ball(Ball(model_origin)-Ball(c.c[6]));
                for(auto& coefficient:z.p) coefficient=coefficient*v;
                z.tail=times(z.tail,v.size());
            }
            if(k==0 || k==3) z.p[0]=z.p[0]-Ball(expected);
            for(int j=0;j<qq;++j) {
                Ball t=row.component%4>=2?imag_part(z.p[j]):real_part(z.p[j]);
                out[j]=sign>0?t:-t;
            }
            out[0].err=add(out[0].err,z.tail);
            return true;
        }
        return false;
    }
};

// Monotonicity of the displacement of an angle-chart letter in the
// three nonnegative variables l/2, |theta|/2, and r.
int fast_domain_rule(const Box& box,Region r,D target) {
    auto ch=[](D x) { Ball e=exp_ball(Ball(x)); return Ball(0.5)*(e+exp_ball(Ball(-x))); };
    auto sh=[](D x) { Ball e=exp_ball(Ball(x)); return Ball(0.5)*(e-exp_ball(Ball(-x))); };
    static const Ball cap=Evaluation::cutoff_norm(target);
    static const Ball minimum=Evaluation::cutoff_norm(lower);
    if(!r.ft && box[0][0]>=0 && box[1][0]>=0 && box[6][0]>=0) {
        auto n=[&](int side) {
            Ball a=sh(box[0][side]*(r.B?2:1));
            if(r.B) return Ball(4)*a*a;
            Ball h=ch(box[6][side]), s=sh(box[6][side]);
            Ball e=exp_ball(Ball(0,box[1][side]));
            Ball b=imag_part(e);
            return Ball(4)*(h*h*a*a+s*s*b*b);
        };
        // At the two padded angle/2 endpoints just beyond pi/2 the
        // lower angle remains a minimum for every non-degenerate box
        // with upper angle within the reduction domain.
        if (box[1][0]<=0x1.921fb54442d18p+0 && lo(n(0)-cap)>0) return 0;
        if (box[1][1]<=0x1.921fb54442d18p+0 && hi(n(1)-minimum)<0) return 1;
    }
    return -1;
}

struct Checks {
    std::map<std::string,unsigned long long> counts;
    unsigned long long &operator[](const std::string& k) { return counts[k]; }
    void print() const { for(auto [k,v]:counts) std::cout << ' ' << k << '=' << v; }
};
struct Proof {
    Region r;
    int fallback;
    D target;
    Checks checks;
    std::ostream& terminal;
    int maximum_depth=0;
    bool bound(const Box& b,const Rows& rows,const std::vector<Word>& words,
               D origin,const Face* face) {
        ++checks["evaluations"];
        Evaluation e(b,r,origin,target);
        Poly q{};
        if(face) {
            Ball a=reciprocal_real(face->parent_radius)*Ball(face->sign);
            q[0]=a*(Ball(e.c.c[face->j])-Ball(face->bound));
            q[1+face->j]=a*Ball(e.c.h[face->j]);
        }
        for(const auto& hint:rows) {
            Poly p;
            if(!e.row(hint,words,p)) { ++checks["condition_failure"]; return false; }
            if(e.short_nonidentity) { ++checks["short_nonidentity"]; return true; }
            accumulate(q,p,Ball(hint.weight));
        }
        for(const auto& v:q) if(!std::isfinite(v.re) || !std::isfinite(v.im) || !std::isfinite(v.err)) return false;
        D bound=sup(q);
        return std::isfinite(bound) && bound<0;
    }
    int bisect(const Box& b,int j,Box& low,Box& high) {
        D mid=(b[j][0]+b[j][1])*0.5;
        if(!(b[j][0]<mid && mid<b[j][1])) return -1;
        low=high=b; low[j][1]=high[j][0]=mid;
        return j;
    }
    bool discharges(const Box& b,const Rows& rows,const std::vector<Word>& words,
                    D origin,const Face* face,int level,int tree_depth) {
        maximum_depth=std::max(maximum_depth,tree_depth);
        // A strict domain violation on the whole slab already proves its
        // exclusion, even when the proposer supplied a face multiplier.
        if(!r.ft && rows.size()==1 && rows[0].type=='D' &&
           (rows[0].index==0 || rows[0].index==1)) {
            int analytic=fast_domain_rule(b,r,target);
            if(analytic>=0) {
                ++checks["certified_subboxes"];
                ++checks["analytic_displacement"];
                ++checks[analytic==0?"analytic_D0":"analytic_D1"];
                return true;
            }
        }
        if(bound(b,rows,words,origin,face)) { ++checks["certified_subboxes"]; return true; }
        if(level==fallback) return false;
        // Order by maximum coordinate amplitude. Normalize the small
        // translation coordinates to roughly the angular scales.
        const D scale[7]={2,1,2,1,1,1,1};
        int j=0;
        for(int k=1;k<7;++k) if(scale[k]*(b[k][1]-b[k][0])>scale[j]*(b[j][1]-b[j][0])) j=k;
        Box low,high;
        if(bisect(b,j,low,high)<0) return false;
        ++checks["fallback_bisect"];
        return discharges(low,rows,words,origin,face,level+1,tree_depth+1) &&
               discharges(high,rows,words,origin,face,level+1,tree_depth+1);
    }
    void gap(const Box& b,const std::string& rule) {
        ++checks["gaps"];
        ++checks["gap_"+rule];
        terminal << "GAP " << rule;
        print_box(terminal,b);
        terminal << '\n';
    }
    std::string rule_name(const Rows& rows) {
        if(rows.size()>1) return "combination";
        const Row& a=rows.front();
        return a.type=='D'?"D"+std::to_string(a.index):std::string(1,a.type);
    }
};

struct Input {
    std::istream& f;
    size_t records=0;
    int byte() {
        int c=f.get();
        if(c==EOF) throw std::runtime_error("truncated hint stream");
        return c;
    }
    void require(int a) {
        if(byte()!=a) throw std::runtime_error("unexpected hint record");
    }
    int varint() {
        unsigned n=0;
        for(int shift=0;shift<=28;shift+=7) {
            unsigned c=byte();
            if(shift==28 && c>7) throw std::runtime_error("invalid varint");
            n|=(c&127)<<shift;
            if(c<128) return static_cast<int>(n);
        }
        throw std::runtime_error("invalid varint");
    }
    template<class T> T binary() {
        char data[sizeof(T)];
        if(!f.read(data,sizeof(T))) throw std::runtime_error("truncated hint number");
        T out;
        std::memcpy(&out,data,sizeof(T));
        if(!std::isfinite(out)) throw std::runtime_error("nonfinite hint number");
        return out;
    }
    Box box() {
        Box b;
        for(auto& d:b) {
            d[0]=binary<D>(); d[1]=binary<D>();
            if(d[0]>d[1] || d[0]<-8 || d[1]>8) throw std::runtime_error("invalid box");
        }
        return b;
    }
    Rows rows(size_t word_count) {
        Rows out;
        int n=byte();
        if(!n || n>64) throw std::runtime_error("invalid row count");
        for(int i=0;i<n;++i) {
            char type=byte();
            int id=varint();
            if(std::string("DWHGE").find(type)==std::string::npos ||
               (type!='D' && static_cast<size_t>(id)>=word_count))
                throw std::runtime_error("unknown row or missing word");
            D mu=type=='W'?binary<float>():1;
            if(!(mu>=0x1p-24 && mu<=0x1p24)) throw std::runtime_error("invalid height shift");
            int component=type=='E'?byte():0;
            if(component>15) throw std::runtime_error("invalid equality component");
            D weight=binary<float>();
            if(!(weight>0)) throw std::runtime_error("nonpositive row weight");
            out.push_back({type,id,mu,component,weight});
        }
        return out;
    }
    Word word() {
        int n=byte();
        if(!n || n>64) throw std::runtime_error("invalid word length");
        Word out;
        for(int i=0;i<n;++i) {
            int c=byte();
            if(c>3) throw std::runtime_error("invalid letter");
            out.push_back(c);
        }
        return out;
    }
};

struct BudgetStop {};

struct Partition {
    Input in;
    Proof proof;
    std::vector<Word> words;
    std::vector<Box> endgame;
    unsigned tasks=0;
    int max_split_depth=0;
    bool upper;
    bool omit_word=false;
    void header() {
        in.require('M');
        int hinted_case=in.byte();
        D hinted_cutoff=in.binary<D>();
        if(hinted_case!=proof.r.B || (hinted_cutoff!=0.775 && hinted_cutoff!=cutoff) ||
           in.binary<D>()!=lower)
            throw std::runtime_error("hint cutoff or case mismatch");
        in.require('V');
        if(in.byte()!=proof.r.ft || in.byte()!=proof.r.gt || in.byte()!=(proof.r.sign>0) ||
           in.binary<D>()!=0.8) throw std::runtime_error("chart mismatch");
    }
    // A shifted hint root must still contain the independent root. Any
    // extra volume certified by a larger hint root is harmless.
    void top() {
        in.require('T');
        if(in.varint()!=0) throw std::runtime_error("bad upper root index");
        Box b=in.box();
        Box expected=envelope(proof.r);
        if(!contains(b,expected)) {
            for(int j=0;j<7;++j) if(b[j][0]>expected[j][0] || b[j][1]<expected[j][1])
                std::cerr << "envelope coordinate " << j << " fails: [" << std::setprecision(17)
                          << b[j][0] << ',' << b[j][1] << "] versus ["
                          << expected[j][0] << ',' << expected[j][1] << "]\n";
            throw std::runtime_error("root does not enclose independent envelope");
        }
        node(b,0,0);
        in.require('Z');
        if(in.f.get()!=EOF) throw std::runtime_error("trailing upper-tree data");
    }
    bool endgame_covers(const Box& b,const std::vector<Box>& allowed) {
        for(const auto& a:allowed) if(contains(a,b)) return true;
        // Exact partition by faces of the allowed boxes, if needed.
        for(const auto& a:allowed) {
            bool disjoint=false;
            for(int j=0;j<7;++j)
                if(b[j][1]<a[j][0] || b[j][0]>a[j][1]) disjoint=true;
            if(disjoint) continue;
            for(int j=0;j<7;++j) for(D x:a[j]) {
                if(b[j][0]<x && x<b[j][1]) {
                    Box lo=b,hi=b; lo[j][1]=hi[j][0]=x;
                    return endgame_covers(lo,allowed) && endgame_covers(hi,allowed);
                }
            }
        }
        return false;
    }
    void node(Box b,int depth,int split_depth) {
        if(depth>512) throw std::runtime_error("excessive hint depth");
        ++proof.checks["hint_boxes"];
        auto next_record=[&]() {
            int record=in.byte();
            while(record=='N') {
                words.push_back(in.word());
                if(omit_word) words.back().clear();
                ++proof.checks["word_definitions"];
                record=in.byte();
            }
            return record;
        };
        int record=next_record();
        while(record=='C') {
            proof.maximum_depth=std::max(proof.maximum_depth,depth);
            ++proof.checks["cut_records"];
            int n=in.byte();
            if(!n || n>14) throw std::runtime_error("bad cut count");
            Box parent=b;
            D origin=(parent[6][0]+parent[6][1])*0.5;
            for(int k=0;k<n;++k) {
                int s=in.byte();
                if(s>=14) throw std::runtime_error("bad cut dimension");
                int j=s/2, sign=s%2?1:-1;
                D bound=in.binary<D>();
                Rows rows=in.rows(words.size());
                if(!(b[j][0]<=bound && bound<=b[j][1]))
                    throw std::runtime_error("cut outside current box");
                int face_index=sign>0?1:0;
                if(b[j][face_index]==bound) continue;
                Face face{j,sign,bound,up((parent[j][1]-parent[j][0])*0.5+1e-15),rows};
                Box slab=b; slab[j][1-face_index]=bound;
                ++proof.checks["face_slabs"];
                ++depth;
                if(proof.discharges(slab,rows,words,origin,&face,0,depth)) {
                    ++proof.checks["closed_face"];
                    ++proof.checks["face_"+proof.rule_name(rows)];
                } else proof.gap(slab,"face_"+proof.rule_name(rows));
                b[j][face_index]=bound;
            }
            record=next_record();
        }
        proof.maximum_depth=std::max(proof.maximum_depth,depth);
        max_split_depth=std::max(max_split_depth,split_depth);
        ++in.records;
        switch(record) {
            case 'S': {
                int j=in.byte();
                Box lo,hi;
                if(j>=7 || proof.bisect(b,j,lo,hi)<0) throw std::runtime_error("invalid hint bisection");
                ++proof.checks["hint_bisect"];
                node(hi,depth+1,split_depth+1);
                node(lo,depth+1,split_depth+1);
                break;
            }
            case 'K': {
                Rows rows=in.rows(words.size());
                std::string name=proof.rule_name(rows);
                D origin=(b[6][0]+b[6][1])*0.5;
                if(proof.discharges(b,rows,words,origin,nullptr,0,depth)) ++proof.checks["closed_"+name];
                else {
                    proof.gap(b,name);
                    for(const auto& hint:rows)
                        if(hint.type!='D') {
                            proof.terminal << "HINT " << hint.type << " mu " << std::setprecision(17) << hint.mu << " word ";
                            for(int l:words.at(hint.index)) proof.terminal << "fFgG"[l];
                            proof.terminal << '\n';
                        }
                }
                break;
            }
            case 'O':
                if(!upper) throw std::runtime_error("open upper leaf in a lower tree");
                proof.terminal << "BOX " << tasks++;
                print_box(proof.terminal,b);
                proof.terminal << '\n';
                ++proof.checks["seed_leaves"];
                break;
            case 'X':
                if(!upper && endgame_covers(b,endgame)) ++proof.checks["endgame_leaves"];
                else proof.gap(b,"unhandled_leaf");
                break;
            case '!':
                if(!upper) throw BudgetStop{};
                [[fallthrough]];
            default: throw std::runtime_error("unknown partition hint byte "+std::to_string(record)+" after "+std::to_string(in.records)+" nodes");
        }
    }
};

std::vector<Box> read_text_boxes(std::istream& stream,const std::string& tag) {
    std::vector<Box> boxes;
    std::string token;
    int id;
    while(stream>>token>>id) {
        if(token!=tag || (tag=="BOX" && id!=static_cast<int>(boxes.size()))) throw std::runtime_error("bad box tag or index");
        Box box;
        for(auto& x:box) for(D& v:x) {
            if(!(stream>>token)) throw std::runtime_error("truncated text box");
            size_t end=0;
            v=std::stod(token,&end);
            if(end!=token.size() || !std::isfinite(v)) throw std::runtime_error("invalid text endpoint");
        }
        for(const auto& x:box) if(x[0]>x[1]) throw std::runtime_error("inverted text interval");
        boxes.push_back(box);
    }
    if(!stream.eof()) throw std::runtime_error("invalid text box file");
    return boxes;
}

int lower_trees(Partition& p,const std::vector<Box>& roots,std::ofstream& checkpoint,
                std::ostream& summary=std::cout) {
    std::vector<bool> seen(roots.size());
    unsigned long long complete=0,gapped=0;
    for(;;) {
        int type=p.in.byte();
        if(type=='Q') break;
        if(type!='T') throw std::runtime_error("expected task tree");
        int id=p.in.varint();
        if(id>=static_cast<int>(roots.size()) || seen[id]) throw std::runtime_error("invalid task index");
        seen[id]=true;
        Box b=p.in.box();
        if(b!=roots[id]) throw std::runtime_error("task root differs from independently reconstructed seed");
        p.words.clear(); p.proof.checks.counts.clear();
        p.proof.maximum_depth=0; p.max_split_depth=0;
        auto start=Clock::now();
        p.proof.terminal << "TASK " << id << '\n';
        try { p.node(b,0,0); }
        catch(const BudgetStop&) { p.proof.gap(b,"proposal_budget"); }
        p.in.require('Z');
        p.proof.terminal << "END_TASK " << id << '\n' << std::flush;
        if(!p.proof.terminal) throw std::runtime_error("task evidence write failed");
        bool gap=p.proof.checks["gaps"]>0;
        if(gap) ++gapped;
        else ++complete;
        checkpoint << (gap?"SKIP ":"OK ") << id << " seconds="
                   << std::chrono::duration<double>(Clock::now()-start).count()
                   << " max_depth=" << p.proof.maximum_depth << " max_split_depth=" << p.max_split_depth;
        for(auto [key,value]:p.proof.checks.counts) checkpoint << ' ' << key << '=' << value;
        checkpoint << std::endl;
        if(!checkpoint) throw std::runtime_error("checkpoint write failed");
    }
    if(p.in.f.get()!=EOF) throw std::runtime_error("trailing lower-tree data");
    summary << "PIPELINE_COMPLETE complete=" << complete << " gapped=" << gapped << '\n';
    return 0;
}

std::vector<Box> read_box_file(const std::string& path,const std::string& tag) {
    std::ifstream input(path);
    if(!input) throw std::runtime_error("cannot open box file: "+path);
    return read_text_boxes(input,tag);
}

std::vector<Box> load_endgame(const std::string& name,const std::string& path) {
    if(name!="A1") throw std::runtime_error("endgame boxes in wrong region");
    auto endgame=read_box_file(path,"SURVIVOR");
    if(endgame.size()!=8) throw std::runtime_error("endgame manifest must contain eight boxes");
    return endgame;
}

int lower_pair(int argc,char** argv) {
    if(argc!=9 && argc!=10)
        throw std::runtime_error("usage: boxcheck pair REGION FALLBACK SEEDS INPUT0 INPUT1 OUTPUT0 OUTPUT1 [ENDGAME]");
    const std::string name=argv[2];
    const Region r=region(name);
    const int fallback=std::stoi(argv[3]);
    if(fallback<0 || fallback>25) throw std::runtime_error("invalid fallback depth");
    const auto roots=read_box_file(argv[4],"BOX");
    const auto endgame=argc==10?load_endgame(name,argv[9]):std::vector<Box>{};
    if(std::string(argv[7])==argv[8]) throw std::runtime_error("paired streams must have different output paths");
    auto worker=[&](int side) {
        try {
            if(std::fegetround()!=FE_TONEAREST) throw std::runtime_error("requires round to nearest");
            std::ifstream stream(argv[5+side],std::ios::binary);
            if(!stream) throw std::runtime_error("cannot open proof stream");
            std::string output=argv[7+side];
            std::ofstream gaps(output+".gaps",std::ios::app);
            std::ofstream checkpoint(output+".checkpoint",std::ios::app);
            if(!gaps || !checkpoint) throw std::runtime_error("cannot open proof output");
            std::ostringstream summary;
            Partition p{{stream},{r,fallback,cutoff,{},gaps},{},endgame,0,0,false,false};
            p.header();
            lower_trees(p,roots,checkpoint,summary);
            return std::pair<int,std::string>{0,summary.str()};
        } catch(const std::exception& e) {
            return std::pair<int,std::string>{1,e.what()};
        }
    };
    auto second=std::async(std::launch::async,worker,1);
    auto a=worker(0);
    auto b=second.get();
    if(a.first==0) std::cout << "stream 0 " << a.second;
    else std::cerr << "REJECT stream 0: " << a.second << '\n';
    if(b.first==0) std::cout << "stream 1 " << b.second;
    else std::cerr << "REJECT stream 1: " << b.second << '\n';
    return a.first || b.first;
}

// The normalized matrices have equal diagonal entries. Their additive
// commutator is diagonal with entries K,-K, where K=f12*g21-f21*g12.
// Taking det([f,g]-I) gives tr([f,g])-2=K^2. The group is discrete,
// torsion-free and nonelementary because the generators do not commute.
// |sinh(x+iy)|^2 = sinh^2(x)+sin^2(y). Below pi/2 the maximum
// in each coordinate is attained at the endpoint of largest modulus.
D sinh_norm_squared_upper(D x,D y) {
    Ball a=Ball(0.5)*(exp_ball(Ball(x))-exp_ball(Ball(-x)));
    D b=1;
    if(y<=0x1.921fb54442d18p+0) b=imag_part(exp_ball(Ball(0,y))).size();
    return add(times(a.size(),a.size()),times(b,b));
}

bool chart_jorgensen_excludes(const Box& box,Region r) {
    Context c(box);
    auto maximum=[&](int j) { return std::max(std::abs(box[j][0]),std::abs(box[j][1])); };
    Ball a=Ball(c.c[0],c.c[1],c.radius[0]);
    Ball b=Ball(c.c[2],c.c[3],c.radius[1]);
    Ball one(1),qa,qb;
    D a2,b2;
    if(r.ft) {
        qa=a*a-one; a2=qa.size();
    } else {
        D n=r.B?2:1;
        a2=sinh_norm_squared_upper(times(n,maximum(0)),times(n,maximum(1)));
    }
    if(r.gt) {
        qb=b*b-one; b2=qb.size();
    } else {
        b2=sinh_norm_squared_upper(maximum(2),maximum(3));
    }
    D k2;
    if(!r.ft && !r.gt) {
        // K = 2*sinh(u)*sinh(v)*sinh(s), s = x4+x6+i*x5.
        D rx=std::max(std::abs(lo(Ball(box[4][0])+Ball(box[6][0]))),
                      std::abs(hi(Ball(box[4][1])+Ball(box[6][1]))));
        k2=times(times(times(4,a2),b2),sinh_norm_squared_upper(rx,maximum(5)));
    } else {
        // In the mixed charts, only one sinh factor remains. In the
        // all-trace chart the coefficient of exp(-s) is qa*qb.
        Ball s=Ball(c.c[4],c.c[5])+Ball(c.c[6]);
        s.err=add(s.err,c.radius[2]);
        Ball q=r.ft?(r.gt?qa*qb:qa):qb;
        D k=(exp_ball(s)-q*exp_ball(-s)).size();
        D outer=r.ft?(r.gt?1:b2):a2;
        k2=times(outer,times(k,k));
    }
    D jf=add(times(4,a2),k2),jg=add(times(4,b2),k2);
    if(std::min(jf,jg)<1) return true;
    auto ch=[](Ball z) { return Ball(0.5)*(exp_ball(z)+exp_ball(-z)); };
    if(!r.ft) a=ch(r.B?Ball(2)*a:a);
    if(!r.gt) b=ch(b);
    // M^n = U_{n-1}(d) M - U_{n-2}(d) I for determinant-one M
    // with equal diagonal entries d. For f^n and g^m, the trace
    // term scales by the corresponding factor, while the commutator
    // term scales by the product. Nonzero powers have the same
    // centralizers as the original elements, so the pair is noncommuting.
    auto best_power_factor=[](Ball diagonal) {
        Ball prior,scale(1);
        D least=1;
        for(int n=2;n<=6;++n) {
            Ball next=Ball(2)*diagonal*scale-prior;
            prior=scale;
            scale=next;
            D a=scale.size();
            least=std::min(least,times(a,a));
        }
        return least;
    };
    D pa=best_power_factor(a),pb=best_power_factor(b);
    D commutator=times(k2,times(pa,pb));
    return add(times(4,std::min(times(pa,a2),times(pb,b2))),commutator)<1;
}

bool jorgensen_excludes(const Box& box,Region r) {
    if(chart_jorgensen_excludes(box,r)) return true;
    Evaluation e(box,r,0,cutoff);
    const Model& f=r.B?e.get({0,0}):e.l[0];
    const Model& g=e.l[2];
    Ball k=e.entry_range(f,1)*e.entry_range(g,2)-e.entry_range(f,2)*e.entry_range(g,1);
    D ab=k.size();
    D a=r.ft?root_up(e.trace_discriminant_sq_upper(0)):
             (e.entry_range(f,0)*e.entry_range(f,0)-Ball(1)).size();
    D b=r.gt?root_up(e.trace_discriminant_sq_upper(2)):
             (e.entry_range(g,0)*e.entry_range(g,0)-Ball(1)).size();
    return add(times(4,std::min(a,b)),times(ab,ab))<1;
}

// At an actual Case A minimal triple every nontrivial word moves p
// at least as far as either of the equal-displacement generators.
// For one angle-chart generator with half-length x, half-angle y and
// distance r from its axis, the change in sinh^2(displacement/2)
// for its nth power is A + (A+B)*sinh^2(r), where
// A=sinh^2(n*x)-sinh^2(x) and B=sin^2(n*y)-sin^2(y).
bool angle_power_excludes(const Box& box,int parameter,int radius) {
    D x=std::max(std::abs(box[parameter][0]),std::abs(box[parameter][1]));
    const auto& angle=box[parameter+1];
    D ymin=angle[0]<=0 && angle[1]>=0?0:std::min(std::abs(angle[0]),std::abs(angle[1]));
    D ymax=std::max(std::abs(angle[0]),std::abs(angle[1]));
    D r=box[radius][0];
    if(r<=0 || ymax>0x1.921fb54442d19p+0) return false;
    auto sh=[](Ball z) { return Ball(0.5)*(exp_ball(z)-exp_ball(-z)); };
    auto sin2=[](Ball z) {
        Ball s=imag_part(exp_ball(Ball(0,1)*z));
        return s*s;
    };
    Ball base=sh(Ball(x)),radial=sh(Ball(r));
    D smin=std::max(0.0,std::min(lo(sin2(Ball(ymin))),lo(sin2(Ball(ymax)))));
    D rmin=std::max(0.0,lo(radial*radial));
    const Ball pi(0x1.921fb54442d18p+1,0,0x1p-51);
    for(int n=2;n<=6;++n) {
        Ball power=sh(Ball(n)*Ball(x));
        // A is nondecreasing in |x|. sin^2 on the powered angle
        // interval takes its maximum at an endpoint or a peak.
        D amax=std::max(0.0,hi(power*power-base*base));
        Ball left=Ball(n)*Ball(ymin),right=Ball(n)*Ball(ymax);
        bool includes_peak=false;
        for(int k=0;k<=3;++k) {
            Ball peak=Ball(k+0.5)*pi;
            if(!(hi(peak)<lo(left) || hi(right)<lo(peak))) includes_peak=true;
        }
        D smax=includes_peak?1:std::min(1.0,std::max(hi(sin2(left)),hi(sin2(right))));
        Ball slope=Ball(amax)+Ball(smax)-Ball(smin);
        if(hi(slope)<0 && hi(Ball(amax)+slope*Ball(rmin))<0) return true;
    }
    return false;
}

std::pair<D,D> absolute_range(const std::array<D,2>& v) {
    D a=std::abs(v[0]),b=std::abs(v[1]);
    return {v[0]<=0 && v[1]>=0?0:std::min(a,b),std::max(a,b)};
}

std::pair<D,D> displacement_range(const Box& box,int parameter,int radius,bool trace) {
    auto [xmin,xmax]=absolute_range(box[parameter]);
    auto [ymin,ymax]=absolute_range(box[parameter+1]);
    D rmin=box[radius][0],rmax=box[radius][1];
    if(!trace) {
        if(ymax>0x1.921fb54442d19p+0) return {-INFINITY,INFINITY};
        auto sine_square=[](D y) { Ball s=imag_part(exp_ball(Ball(0,y))); return s*s; };
        auto at=[](D x,D r,D sine) {
            Ball ex=exp_ball(Ball(x)),inv=exp_ball(Ball(-x));
            Ball er=exp_ball(Ball(r)),invr=exp_ball(Ball(-r));
            Ball sx=Ball(0.5)*(ex-inv),sr=Ball(0.5)*(er-invr),cr=Ball(0.5)*(er+invr);
            return Ball(4)*(sx*sx*cr*cr+Ball(sine)*sr*sr);
        };
        D sl=std::max(0.0,std::min(lo(sine_square(ymin)),lo(sine_square(ymax))));
        D su=ymax>0x1.921fb54442d18p+0?1:hi(sine_square(ymax));
        return {lo(at(xmin,std::max(0.0,rmin),sl)),hi(at(xmax,std::max(0.0,rmax),su))};
    }

    // Trace chart: N=2(X+Y)+t+Q/t with X=Re(d)^2, Y=Im(d)^2,
    // t=exp(2r), and Q=|d^2-1|^2=(X+Y-1)^2+4Y.
    D xl=std::max(0.0,lo(Ball(xmin)*Ball(xmin))),xu=hi(Ball(xmax)*Ball(xmax));
    D yl=std::max(0.0,lo(Ball(ymin)*Ball(ymin))),yu=hi(Ball(ymax)*Ball(ymax));
    D separation=std::max({0.0,lo(Ball(xl)+Ball(yl)-Ball(1)),lo(Ball(1)-Ball(xu)-Ball(yl))});
    D ql=std::max(0.0,lo(Ball(separation)*Ball(separation)+Ball(4)*Ball(yl)));
    auto q=[&](D x) { Ball z=Ball(x)+Ball(yu)-Ball(1); return hi(z*z+Ball(4)*Ball(yu)); };
    D qu=std::max(q(xl),q(xu));
    D tl=lo(exp_ball(Ball(2)*Ball(rmin))),tu=hi(exp_ball(Ball(2)*Ball(rmax)));
    auto f=[](D t,D value) { return Ball(t)+Ball(value)*reciprocal_real(t); };
    // t+Q/t has its minimum at sqrt(Q) and its maximum at an endpoint.
    D low=tl;
    if(lo(Ball(tl)*Ball(tl))>=ql) low=lo(f(tl,ql));
    else if(hi(Ball(tu)*Ball(tu))<=ql) low=lo(f(tu,ql));
    else if(ql>0) low=lo(Ball(2)*root_real(ql));
    D high=std::max(hi(f(tl,qu)),hi(f(tu,qu)));
    return {lo(Ball(2)*(Ball(xl)+Ball(yl))+Ball(low)-Ball(2)),
            hi(Ball(2)*(Ball(xu)+Ball(yu))+Ball(high)-Ball(2))};
}

int excluding_domain_rule(const Box& box,Region r) {
    static const Ball cap=Evaluation::cutoff_norm(cutoff),minimum=Evaluation::cutoff_norm(lower);
    auto [al,au]=displacement_range(box,0,6,r.ft);
    auto [bl,bu]=displacement_range(box,2,4,r.gt);
    if(std::max(al,bl)>hi(cap)) return 0;
    if(std::min(au,bu)<lo(minimum)) return 1;
    if(bl>au) return 2;
    if(al>bu) return 3;
    return -1;
}

enum class Screen { Jorgensen, AnglePower, Domain };

int preliminary_scan(int argc,char** argv,Screen kind) {
    if(argc!=6) throw std::runtime_error("usage: boxcheck jscan|pscan|dscan REGION DEPTH SEEDS CHECKPOINT");
    Region r=region(argv[2]);
    bool angle_power=kind==Screen::AnglePower;
    bool domain=kind==Screen::Domain;
    if(angle_power && (r.B || (r.ft && r.gt))) throw std::runtime_error("pscan requires a Case A angle chart");
    if(domain && r.B) throw std::runtime_error("dscan requires Case A");
    int cap=std::stoi(argv[3]);
    if(cap<0 || cap>8) throw std::runtime_error("invalid scan depth");
    const auto roots=read_box_file(argv[4],"BOX");
    std::ofstream out(argv[5]);
    if(!out) throw std::runtime_error("cannot open scan checkpoint");
    Proof shape{r,0,cutoff,{},out};
    unsigned leaves=0, deepest=0, visits=0;
    std::array<unsigned,4> domain_leaves{};
    auto scan=[&](auto&& self,const Box& box,int depth)->bool {
        ++visits;
        deepest=std::max(deepest,static_cast<unsigned>(depth));
        bool closes;
        if(angle_power)
            closes=(!r.ft && angle_power_excludes(box,0,6)) ||
                   (!r.gt && angle_power_excludes(box,2,4));
        else if(domain) {
            int rule=excluding_domain_rule(box,r);
            closes=rule>=0;
            if(closes) ++domain_leaves[rule];
        }
        else closes=jorgensen_excludes(box,r);
        if(closes) { ++leaves; return true; }
        if(depth==cap) return false;
        int j=angle_power && r.ft?2:0;
        for(int i=j+1;i<7;++i) {
            if((angle_power || domain) && i==5) continue;
            if(angle_power && r.ft && i==6) continue;
            if(box[i][1]-box[i][0]>box[j][1]-box[j][0]) j=i;
        }
        Box lo,hi;
        if(shape.bisect(box,j,lo,hi)<0) return false;
        return self(self,lo,depth+1) && self(self,hi,depth+1);
    };
    unsigned complete=0;
    auto start=Clock::now();
    for(size_t id=0;id<roots.size();++id) {
        auto begun=Clock::now();
        leaves=0; deepest=0; visits=0;
        domain_leaves.fill(0);
        if(scan(scan,roots[id],0)) {
            ++complete;
            out << "OK " << id << " seconds=" << std::chrono::duration<double>(Clock::now()-begun).count()
                << " max_depth=" << deepest << " max_split_depth=" << deepest
                << " certified_subboxes=" << leaves << " evaluations=" << visits;
            if(domain) {
                for(int rule=0;rule<4;++rule)
                    if(domain_leaves[rule]) out << " closed_D" << rule << '=' << domain_leaves[rule];
            } else out << (angle_power?" closed_P=":" closed_J=") << leaves;
            out << " gaps=0\n";
        }
    }
    out.flush();
    if(!out) throw std::runtime_error("cannot write scan checkpoint");
    std::cout << argv[2] << (angle_power?" power scan: ":domain?" domain scan: ":" J scan: ")
              << complete << " of " << roots.size() << " seeds closed in "
              << std::chrono::duration<double>(Clock::now()-start).count() << " seconds\n";
    return 0;
}

int main(int argc,char** argv) {
    try {
        if(std::fegetround()!=FE_TONEAREST) throw std::runtime_error("requires round to nearest");
        if(argc>=2 && std::string(argv[1])=="pair") return lower_pair(argc,argv);
        if(argc>=2 && std::string(argv[1])=="jscan") return preliminary_scan(argc,argv,Screen::Jorgensen);
        if(argc>=2 && std::string(argv[1])=="pscan") return preliminary_scan(argc,argv,Screen::AnglePower);
        if(argc>=2 && std::string(argv[1])=="dscan") return preliminary_scan(argc,argv,Screen::Domain);
        if(argc==3 && std::string(argv[1])=="envelope") {
            print_box(std::cout,envelope(region(argv[2]))); std::cout << '\n'; return 0;
        }
        if(argc<5) throw std::runtime_error("usage: boxcheck top REGION OUT FALLBACK < HINTS or boxcheck lower REGION OUT FALLBACK SEEDS CHECKPOINT [ENDGAME] < HINTS");
        std::string mode=argv[1],name=argv[2];
        Region r=region(name);
        std::string path=argv[3];
        int fallback=std::stoi(argv[4]);
        if(fallback<0 || fallback>25) throw std::runtime_error("invalid fallback depth");
        std::ofstream out(path,mode=="lower"?std::ios::app:std::ios::out);
        if(!out) throw std::runtime_error("cannot open output");
        Partition p{{std::cin},{r,fallback,cutoff,{},out},{},{},0,0,mode=="top",argc>5 && std::string(argv[5])=="remove-word"};
        const auto start=Clock::now();
        p.header();
        if(p.upper) p.top();
        else if(mode=="lower") {
            if(argc!=7 && argc!=8) throw std::runtime_error("expected seeds, checkpoint, and optional endgame list");
            std::ofstream checkpoint(argv[6],std::ios::app);
            if(!checkpoint) throw std::runtime_error("cannot open checkpoint");
            if(argc==8) p.endgame=load_endgame(name,argv[7]);
            return lower_trees(p,read_box_file(argv[5],"BOX"),checkpoint);
        } else throw std::runtime_error("unknown mode");
        out.flush();
        if(!out) throw std::runtime_error("output write failed");
        std::cout << name << ' ' << mode << " max_depth=" << p.proof.maximum_depth
                  << " max_split_depth=" << p.max_split_depth << " seconds="
                  << std::chrono::duration<double>(Clock::now()-start).count();
        p.proof.checks.print();
        std::cout << '\n';
        return p.proof.checks["gaps"]?2:0;
    } catch(const std::exception& e) {
        std::cerr << "REJECT " << e.what() << '\n';
        return 1;
    }
}
