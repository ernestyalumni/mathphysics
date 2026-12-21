// Independent sparse CPU modular same-R pair pilot on sealed cap-two arrays.
// No primary GEMM, CUDA, or dense ancestor-pair contraction is used.
#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <cstdlib>
#include <system_error>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace fs = std::filesystem;
using U = std::uint32_t;
using V = std::uint64_t;
using Entry = std::pair<U,U>;
using Sparse = std::vector<Entry>;
using Rows = std::vector<Sparse>;
using Key = std::array<int,9>;

struct Field {
    U p;
    std::unordered_map<U,U> inverses;
    U add(U a,U b) const {
        V x=V(a)+b;
        return U(x>=p?x-p:x);
    }
    U mul(U a,U b) const { return U(V(a)*b%p); }
    U pow(U x,U e) const {
        U ans=1;
        while(e) {
            if(e&1) ans=mul(ans,x);
            x=mul(x,x);
            e>>=1;
        }
        return ans;
    }
    U decimal(const std::string& s,bool positive=false) const {
        if(s.empty()) throw std::runtime_error("empty decimal");
        bool neg=s[0]=='-';
        std::size_t start=neg?1:0;
        if((positive&&neg)||start==s.size()||(s[start]=='0'&&s.size()!=start+1)
           ||(neg&&s[start]=='0')) throw std::runtime_error("noncanonical decimal");
        U value=0;
        for(std::size_t i=start;i<s.size();++i) {
            if(s[i]<'0'||s[i]>'9') throw std::runtime_error("nondecimal coefficient");
            value=U((V(value)*10+U(s[i]-'0'))%p);
        }
        return neg&&value?p-value:value;
    }
    U rational(const std::string& n,const std::string& d) {
        if(d=="0") throw std::runtime_error("zero denominator");
        U a=decimal(n), b=decimal(d,true);
        if(!b) throw std::runtime_error("inadmissible denominator modulo prime");
        auto it=inverses.find(b);
        if(it==inverses.end()) it=inverses.emplace(b,pow(b,p-2)).first;
        return mul(a,it->second);
    }
};

static bool prime(U p) {
    if(p<= (U(1)<<30)||p>2147483647U||!(p&1)) return false;
    for(U d=3;V(d)*d<=p;d+=2) if(p%d==0) return false;
    return true;
}

static std::vector<std::string> split(const std::string& line) {
    std::vector<std::string> out;
    std::size_t start=0;
    for(std::size_t i=0;i<=line.size();++i) if(i==line.size()||line[i]==',') {
        out.push_back(line.substr(start,i-start));
        start=i+1;
    }
    return out;
}

static U index(const std::string& s) {
    U x=0;
    auto result=std::from_chars(s.data(),s.data()+s.size(),x);
    if(result.ec!=std::errc()||result.ptr!=s.data()+s.size()||std::to_string(x)!=s)
        throw std::runtime_error("noncanonical sparse index");
    return x;
}

static std::ifstream open_file(const fs::path& path,const std::string& header) {
    std::ifstream input(path);
    std::string line;
    if(!input||!std::getline(input,line)||line!=header)
        throw std::runtime_error("input header mismatch: "+path.filename().string());
    return input;
}

static std::vector<Key> center_labels() {
    std::vector<Key> labels;
    for(int n1=0;n1<=2;++n1) for(int n2=0;n2<=2;++n2) for(int n3=0;n3<=2;++n3)
        for(int r1=0;r1<=2*n1;r1+=2) for(int r2=0;r2<=2*n2;r2+=2)
            for(int r3=0;r3<=2*n3;r3+=2)
                for(int ell=std::abs(r1-r2);ell<=r1+r2;ell+=2)
                    for(int R=std::abs(ell-r3);R<=ell+r3;R+=2)
                        labels.push_back({n1,n2,n3,r1,r2,r3,ell,R,R/2});
    std::sort(labels.begin(),labels.end());
    if(labels.size()!=630) throw std::runtime_error("center dimension");
    return labels;
}

using LocalLabel=std::array<int,3>;
static std::vector<LocalLabel> local_labels(int cap) {
    std::vector<LocalLabel> labels;
    for(int n=0;n<=cap;++n) for(int p=0;p<=n;++p) for(int q=0;q<=n;++q)
        labels.push_back({n,p,q});
    return labels;
}
static const LocalLabel& matrix_label(U idx,int cap) {
    static const auto y=local_labels(2),g=local_labels(8);
    const auto& labels=(cap==2?y:g);
    if(idx>=labels.size()) throw std::runtime_error("matrix index range");
    return labels[idx];
}
static int weight(U idx,int cap) {
    const auto& label=matrix_label(idx,cap);
    return label[1]-label[2];
}
static int spin(U idx,int cap) {
    return matrix_label(idx,cap)[0];
}
static std::vector<std::array<int,6>> projected_labels() {
    std::vector<std::array<int,6>> labels;
    for(int a=0;a<=2;++a) for(int b=0;b<=2;++b) for(int c=0;c<=2;++c)
        for(int R=0;R<=2*a;R+=2) for(int S=0;S<=2*b;S+=2)
            for(int T=0;T<=2*c;T+=2)
                if(std::abs(R-S)<=T&&T<=R+S) labels.push_back({a,b,c,R,S,T});
    if(labels.size()!=99) throw std::runtime_error("compact color dimension");
    return labels;
}

static Rows read_center(const fs::path& root,const std::string& kind,
                        const std::vector<Key>& labels,Field& field) {
    Rows rows(labels.size());
    const auto pbasis=projected_labels();
    unsigned long long count=0;
    for(int a=0;a<=2;++a) for(int c=0;c<=2;++c) for(int b=0;b<=2;++b) {
        const std::string block=std::to_string(a)+std::to_string(b)+std::to_string(c);
        auto input=open_file(root/block/("center-"+kind+".csv"),
                             "center_flat,flat,re_num,re_den,im_num,im_den");
        std::string line;
        bool first=true;
        U previous_row=0,previous_flat=0;
        while(std::getline(input,line)) {
            auto fields=split(line);
            if(fields.size()!=6||fields[4]!="0"||fields[5]!="1"||fields[2]=="0")
                throw std::runtime_error("nonreal or zero center entry");
            U row=index(fields[0]),flat=index(fields[1]);
            if(row>=labels.size()||labels[row][0]!=a||labels[row][1]!=b||labels[row][2]!=c
               ||(!first&&(row<previous_row||(row==previous_row&&flat<=previous_flat))))
                throw std::runtime_error("center sparse order/label");
            first=false; previous_row=row; previous_flat=flat;
            U g=flat%285,q=flat/285;
            if(spin(g,8)>a+b+2*c) throw std::runtime_error("shared spin");
            if(kind=="H") {
                if(flat>=782040) throw std::runtime_error("H shape");
                U y1=q/196,y2=(q/14)%14,y3=q%14;
                if(spin(y1,2)!=a||spin(y2,2)!=b||spin(y3,2)!=c||
                   weight(y1,2)+weight(y2,2)+weight(y3,2)+weight(g,8)!=0)
                    throw std::runtime_error("H label/charge");
            } else if(flat>=28215||weight(g,8)!=0||pbasis[q][0]!=a||
                      pbasis[q][1]!=b||pbasis[q][2]!=c)
                throw std::runtime_error("PH shape/charge/labels");
            U val=field.rational(fields[2],fields[3]);
            if(val) rows[row].emplace_back(flat,val);
            ++count;
        }
    }
    unsigned long long expected=kind=="H"?371459:23700;
    if(count!=expected) throw std::runtime_error("sealed center support count");
    return rows;
}

using Columns=std::vector<Sparse>;

static Columns read_map(const fs::path& bundle,const std::string& name,
                        U rows,U cols,Field& field,unsigned expected) {
    auto input=open_file(bundle/(name+".csv"),"row,col,re_num,re_den,im_num,im_den");
    Columns out(cols);
    std::string line;
    bool first=true;
    U last_i=0,last_j=0;
    unsigned count=0;
    while(std::getline(input,line)) {
        auto f=split(line);
        if(f.size()!=6||f[4]!="0"||f[5]!="1"||f[2]=="0")
            throw std::runtime_error("map coefficient reality");
        U i=index(f[0]),j=index(f[1]);
        if(i>=rows||j>=cols||(!first&&(i<last_i||(i==last_i&&j<=last_j))))
            throw std::runtime_error("map range/order");
        first=false; last_i=i; last_j=j;
        if((name=="Wy"&&weight(i,2)+weight(j,2)!=0)
           ||(name=="G"&&weight(i,8)+weight(j,8)!=0)
           ||(name=="my"&&weight(i,2)!=0)||(name=="mg"&&weight(i,8)!=0))
            throw std::runtime_error("map violates charge");
        U x=field.rational(f[2],f[3]);
        if(x) out[j].emplace_back(i,x);
        ++count;
    }
    if(count!=expected) throw std::runtime_error("sealed map support count");
    if(name=="Wy"||name=="G"||name=="W0") {
        for(U j=0;j<cols;++j) for(auto [i,x]:out[j]) {
            const auto& reverse=out[i];
            auto it=std::lower_bound(reverse.begin(),reverse.end(),j,
                                     [](const Entry& e,U key){return e.first<key;});
            if(it==reverse.end()||it->first!=j||it->second!=x)
                throw std::runtime_error("modular Gram symmetry");
        }
    }
    return out;
}

static std::vector<U> mean_vector(const Columns& map,U length) {
    std::vector<U> v(length);
    if(map.size()!=1) throw std::runtime_error("mean must be original column");
    for(auto [i,x]:map[0]) v[i]=x;
    return v;
}

struct Averaged {
    Rows z,u,u0;
    std::vector<U> means;
};

static Sparse collect(const std::vector<U>& values) {
    Sparse result;
    for(U i=0;i<values.size();++i) if(values[i]) result.emplace_back(i,values[i]);
    return result;
}

static Averaged averages(const Rows& H,const Rows& PH,const std::vector<U>& my,
                         const std::vector<U>& mg,const Field& field) {
    Averaged out{Rows(630),Rows(630),Rows(630),std::vector<U>(630)};
    for(U i=0;i<630;++i) {
        std::vector<U> z(285),u(2744),u0(99);
        for(auto [flat,c]:H[i]) {
            U g=flat%285,q=flat/285;
            U y1=q/196,y2=(q/14)%14,y3=q%14;
            U w=field.mul(field.mul(my[y1],my[y2]),my[y3]);
            z[g]=field.add(z[g],field.mul(c,w));
            u[q]=field.add(u[q],field.mul(c,mg[g]));
        }
        for(auto [flat,c]:PH[i]) {
            U g=flat%285,y=flat/285;
            u0[y]=field.add(u0[y],field.mul(c,mg[g]));
        }
        for(U j=0;j<285;++j) out.means[i]=field.add(out.means[i],field.mul(z[j],mg[j]));
        out.z[i]=collect(z); out.u[i]=collect(u); out.u0[i]=collect(u0);
    }
    return out;
}

struct RightTransform {
    std::vector<U> dims,stride;
    std::vector<const Columns*> maps;
    std::vector<std::vector<unsigned char>> prefix_allowed;
    std::vector<U> accum,touched;
    std::vector<unsigned char> marked;
    const Field& field;

    RightTransform(const Rows& rows,const std::vector<U>& group,
                   std::vector<U> lengths,std::vector<const Columns*> column_maps,
                   const Field& f):dims(std::move(lengths)),maps(std::move(column_maps)),field(f) {
        stride.resize(dims.size());
        U count=1;
        for(std::size_t i=dims.size();i>0;--i) {
            stride[i-1]=count;
            count*=dims[i-1];
        }
        accum.resize(count); marked.resize(count);
        for(U s:stride) {
            prefix_allowed.emplace_back(count/s,0);
            for(U row:group) for(auto [key,value]:rows[row])
                prefix_allowed.back()[key/s]=1;
        }
    }
    Sparse apply(const Sparse& input) {
        Sparse current=input;
        for(std::size_t axis=0;axis<dims.size();++axis) {
            U s=stride[axis],dim=dims[axis];
            touched.clear();
            for(auto [flat,val]:current) {
                U col=(flat/s)%dim,base=flat-col*s;
                for(auto [target,w]:(*maps[axis])[col]) {
                    U key=base+target*s;
                    if(!prefix_allowed[axis][key/s]) continue;
                    if(!marked[key]) { marked[key]=1; touched.push_back(key); }
                    accum[key]=field.add(accum[key],field.mul(val,w));
                }
            }
            current.clear();
            current.reserve(touched.size());
            for(U key:touched) {
                if(accum[key]) current.emplace_back(key,accum[key]);
                accum[key]=0; marked[key]=0;
            }
        }
        return current;
    }
};

static void pair_matrix(const std::string& moment,const Rows& rows,
                        const std::vector<std::vector<U>>& groups,
                        std::vector<U> dims,std::vector<const Columns*> maps,
                        const Field& field,std::ostream& output) {
    U space=1;
    for(U d:dims) space*=d;
    for(U ri=0;ri<groups.size();++ri) {
        const auto& group=groups[ri];
        const U n=U(group.size());
        RightTransform transform(rows,group,dims,maps,field);
        std::vector<Sparse> inverted(space);
        for(U l=0;l<n;++l) for(auto [key,value]:rows[group[l]])
            inverted[key].emplace_back(l,value);
        std::vector<U> matrix(n*n);
        for(U r=0;r<n;++r) {
            const auto transformed=transform.apply(rows[group[r]]);
            for(auto [key,value]:transformed) for(auto [l,c]:inverted[key]) {
                U location=l*n+r;
                matrix[location]=field.add(matrix[location],field.mul(c,value));
            }
        }
        for(U l=0;l<n;++l) for(U r=0;r<n;++r) {
            if(matrix[l*n+r]!=matrix[r*n+l]) throw std::runtime_error("pair symmetry");
            output<<moment<<','<<2*ri<<','<<group[l]<<','<<group[r]<<','
                  <<matrix[l*n+r]<<",0\n";
        }
        std::cout<<moment<<" R="<<2*ri<<" rows="<<n<<" complete\n"<<std::flush;
    }
}

int main(int argc,char** argv) {
    try {
        if(argc!=5) throw std::runtime_error("usage: pilot F6_DIR E2C_DIR PRIME NEW_CSV");
        fs::path root(argv[1]),bundle(argv[2]),dest(argv[4]);
        U p=index(argv[3]);
        if(!prime(p)||fs::exists(dest)) throw std::runtime_error("invalid prime or existing output");
        Field field{p,{}};
        const auto labels=center_labels();
        std::vector<std::vector<U>> groups(7);
        for(U i=0;i<labels.size();++i) groups[labels[i][7]/2].push_back(i);
        const std::array<U,7> expected{99,204,183,99,36,8,1};
        for(U i=0;i<7;++i) if(groups[i].size()!=expected[i])
            throw std::runtime_error("R multiplicity");
        auto H=read_center(root,"H",labels,field),PH=read_center(root,"PH",labels,field);
        auto wy=read_map(bundle,"Wy",14,14,field,56);
        auto g=read_map(bundle,"G",285,285,field,7809);
        auto w0=read_map(bundle,"W0",99,99,field,1313);
        auto my=mean_vector(read_map(bundle,"my",14,1,field,6),14);
        auto mg=mean_vector(read_map(bundle,"mg",285,1,field,45),285);
        auto a=averages(H,PH,my,mg,field);
        std::ofstream output(dest);
        if(!output) throw std::runtime_error("could not create output");
        output<<"moment,R,left_center_flat,right_center_flat,re,im\n";
        for(U i=0;i<labels.size();++i) {
            if(labels[i][7]==0) output<<"M,0,"<<i<<",-1,"<<a.means[i]<<",0\n";
            else if(a.means[i]) throw std::runtime_error("nontrivial mean modulo prime");
        }
        pair_matrix("Z",a.z,groups,{285},{&g},field,output);
        pair_matrix("U",a.u,groups,{14,14,14},{&wy,&wy,&wy},field,output);
        pair_matrix("V",H,groups,{14,14,14,285},{&wy,&wy,&wy,&g},field,output);
        pair_matrix("U0",a.u0,groups,{99},{&w0},field,output);
        pair_matrix("V0",PH,groups,{99,285},{&w0,&g},field,output);
        output.flush();
        if(!output) throw std::runtime_error("output I/O");
        std::cout<<"complete one-prime exact raw residue matrix with 99 means and "
                 <<"480340 pair rows\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<"\n";
        return 1;
    }
}
