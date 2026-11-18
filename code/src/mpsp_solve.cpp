// Generic Multiple-Pairs Shortest-Path Interdiction.
// Separate executable: legacy apsp_solve remains completely unchanged.
// --pairs is OPTIONAL: absent means all ordered distinct pairs (APSP).
#include <cstdlib>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include "gurobi_c++.h"
#include "big_m.hpp"
#include "instance.hpp"
#include "shortest_paths.hpp"
#include "solver.hpp"

using namespace apsp;
using Pair=std::pair<int,int>;
using Group=std::vector<int>;
using Groups=std::vector<Group>;
struct Options{
    std::string input,pairs,model="benders",aggregation="root",lifting="standard",big_m="top_n1_tight",summary,svi="off",nodefile_dir;
    double mem_limit=0;   // GB; 0 = no limit
    double time_limit=300;
    int threads=1,scenario_limit=3000;
    bool check=false,lp_bound=false,svi_cutoff=false;
};
Options arguments(int argc,char**argv){
    if(argc<2)throw std::runtime_error("Usage: mpsp_solve INSTANCE [--pairs FILE] [--model compact|benders|covering] [--aggregation global|root|pair] [--lifting standard|tree|exact] [--big-m RULE|dtop|dflow] [--time-limit S] [--threads N] [--scenario-limit N] [--check-optimum] [--summary FILE] [--svi off|basic|cardinality] [--svi-cutoff] [--lp-bound] [--mem-limit GB] [--nodefile-dir DIR]");
    Options o;o.input=argv[1];
    for(int i=2;i<argc;i++){
        std::string a=argv[i];
        if(a=="--check-optimum"){o.check=true;continue;}
        if(a=="--lp-bound"){o.lp_bound=true;continue;}
        if(a=="--svi-cutoff"){o.svi_cutoff=true;continue;}
        if(++i>=argc)throw std::runtime_error("Missing argument to "+a);
        std::string v=argv[i];
        if(a=="--pairs")o.pairs=v;
        else if(a=="--model")o.model=v;
        else if(a=="--aggregation")o.aggregation=v;
        else if(a=="--lifting")o.lifting=v;
        else if(a=="--big-m")o.big_m=v;
        else if(a=="--time-limit")o.time_limit=std::stod(v);
        else if(a=="--threads")o.threads=std::stoi(v);
        else if(a=="--scenario-limit")o.scenario_limit=std::stoi(v);
        else if(a=="--summary")o.summary=v;
        else if(a=="--svi")o.svi=v;
        else if(a=="--mem-limit")o.mem_limit=std::stod(v);
        else if(a=="--nodefile-dir")o.nodefile_dir=v;
        else throw std::runtime_error("Unknown option "+a);
    }
    if(o.model!="compact"&&o.model!="benders"&&o.model!="covering")throw std::runtime_error("Invalid model");
    if(o.svi!="off"&&o.svi!="basic"&&o.svi!="cardinality")throw std::runtime_error("Invalid SVI");
    if(o.model=="benders"&&o.svi!="off")throw std::runtime_error("SVIs require --model compact or covering");
    if(o.model=="covering"&&o.svi=="off")o.svi="basic";   // covering: always SVIs, as in apsp_solve
    if(o.svi_cutoff&&(o.model!="compact"||o.svi=="off"))throw std::runtime_error("--svi-cutoff requires --model compact and --svi");
    if(o.aggregation!="global"&&o.aggregation!="root"&&o.aggregation!="pair")throw std::runtime_error("Invalid aggregation");
    if(o.lifting!="standard"&&o.lifting!="tree"&&o.lifting!="exact")throw std::runtime_error("Invalid lifting");
    if(o.model!="benders"&&o.lifting!="standard")throw std::runtime_error("Lifting requires Benders");
    return o;
}
// CSV summary: one row per run, appended (header written for a new file).
const std::vector<std::string> COLUMNS={
    "Code Version","Instance","n","m","Budget","Pairs File","Pairs","Roots",
    "Model","Aggregation","Lifting","Big-M","Status","Objective","Bound","Gap","Nodes",
    "Rounds","Cuts","Big-M Time","Build Time","Solver Time","Total Time","Enumeration Time",
    "Big-M Mean","Big-M Median","Big-M Zero Share","Below Base Share",
    "Enumerated Optimum","Matches Optimum","Error","SVI","SVIs Added","Solutions Evaluated","LP Bound","LP Time",
    "Certified By","Search Bound","SVI Cutoff"};
std::string fmt(double v){
    if(std::isnan(v))return "";
    if(std::isinf(v))return v>0?"inf":"-inf";
    std::ostringstream s;s<<std::setprecision(10)<<v;return s.str();
}
std::string csv_escape(const std::string& s){
    if(s.find_first_of(",\"\n")==std::string::npos)return s;
    std::string out="\"";
    for(char c:s)out+=(c=='"')?std::string("\"\""):std::string(1,c);
    return out+"\"";
}
std::string shell(const std::string& cmd){
    std::string out;
    FILE* p=popen(cmd.c_str(),"r");
    if(!p)return out;
    char buf[256];
    while(fgets(buf,sizeof buf,p))out+=buf;
    pclose(p);
    while(!out.empty()&&(out.back()=='\n'||out.back()==' '))out.pop_back();
    return out;
}
// Git hash of the sources, as in apsp_solve ("-dirty" with uncommitted changes).
std::string code_version(){
    // A battery pins the version at launch (run.sh), so that later commits of
    // results or of the paper do not change the hash of its rows.
    if(const char* v=std::getenv("APSP_CODE_VERSION"))if(*v)return v;
    std::string dir=APSP_SOURCE_DIR;
    std::string hash=shell("git -C '"+dir+"' rev-parse --short HEAD 2>/dev/null");
    if(hash.empty()){
        std::ifstream f(dir+"/VERSION");
        std::string v;
        return (f>>v)?v:"unknown";
    }
    std::string dirty=shell("git -C '"+dir+"' status --porcelain -- . 2>/dev/null");
    return hash+(dirty.empty()?"":"-dirty");
}
void write_row(const std::string& file,std::map<std::string,std::string>& row){
    namespace fs=std::filesystem;
    fs::path parent=fs::path(file).parent_path();
    if(!parent.empty())fs::create_directories(parent);
    bool header=!fs::exists(file)||fs::file_size(file)==0;
    std::ofstream csv(file,std::ios::app);
    if(header){for(size_t c=0;c<COLUMNS.size();c++)csv<<(c?",":"")<<COLUMNS[c];csv<<"\n";}
    for(size_t c=0;c<COLUMNS.size();c++)csv<<(c?",":"")<<csv_escape(row[COLUMNS[c]]);
    csv<<"\n";
}
double since(std::chrono::steady_clock::time_point t){
    return std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
}
std::vector<Pair> read_pairs(const Instance& g,const std::string& file){
    std::vector<Pair> p;
    if(file.empty()){
        for(int w=0;w<g.n;w++)for(int t=0;t<g.n;t++)if(w!=t)p.push_back({w,t});
        return p;
    }
    std::map<int,int> labels;
    for(int i=0;i<g.n;i++)labels[g.label[i]]=i;
    std::ifstream in(file);
    if(!in)throw std::runtime_error("Cannot read pairs file "+file);
    std::set<Pair> pairs;
    std::string line;
    while(std::getline(in,line)){
        auto first=line.find_first_not_of(" \t\r");
        if(first==std::string::npos||line[first]=='#'||line[first]=='%')continue;
        std::istringstream ss(line.substr(first));
        int w,t;
        if(!(ss>>w>>t)||!labels.count(w)||!labels.count(t)||w==t)
            throw std::runtime_error("Invalid requested pair: "+line);
        pairs.insert({labels.at(w),labels.at(t)});
    }
    p.assign(pairs.begin(),pairs.end());
    if(p.empty())throw std::runtime_error("Empty pairs set");
    return p;
}
Groups groups_of(const std::vector<Pair>& pairs,const std::string& aggregation){
    if(aggregation=="global"){
        Group g(pairs.size());std::iota(g.begin(),g.end(),0);return {g};
    }
    Groups result;
    if(aggregation=="pair"){
        for(int i=0;i<(int)pairs.size();i++)result.push_back({i});
    }else{
        std::map<int,Group> roots;
        for(int i=0;i<(int)pairs.size();i++)roots[pairs[i].first].push_back(i);
        for(const auto& e:roots)result.push_back(e.second);
    }
    return result;
}
struct Paths{
    std::vector<double> dist;
    std::vector<std::vector<int>> arcs;
};
struct PathOracle{
    const Instance& g;
    const BigM& bm;
    const std::vector<Pair>& pairs;
    Dijkstra dij;
    std::map<int,std::vector<int>> requested;
    PathOracle(const Instance& gg,const BigM& b,const std::vector<Pair>& p):
        g(gg),bm(b),pairs(p),dij(g){
        for(int i=0;i<(int)p.size();i++)requested[p[i].first].push_back(i);
    }
    Paths evaluate(const std::vector<double>& x,bool remove=false){
        Paths out;
        out.dist.resize(pairs.size());
        out.arcs.resize(pairs.size());
        std::vector<double> lengths;
        for(auto const& root:requested){
            const int w=root.first;
            if(remove){
                std::vector<char> removed(g.m(),0);
                for(int a=0;a<g.m();a++)removed[a]=x[a]>0.5;
                lengths=removal_weights(g,removed);
            }else penalized_weights(g,bm.row(w),x,lengths);
            dij.run(w,lengths);
            for(int k:root.second){
                int v=pairs[k].second;
                out.dist[k]=dij.dist()[v];
                if(!std::isfinite(out.dist[k]))throw std::runtime_error("A requested pair is disconnected");
                auto& path=out.arcs[k];
                for(int hops=0;v!=w;hops++){
                    if(hops>=g.n)throw std::runtime_error("Invalid shortest-path predecessor chain");
                    int a=dij.pred_arc()[v];
                    if(a<0)throw std::runtime_error("Missing predecessor");
                    path.push_back(a);
                    v=g.arcs[a].tail;
                }
            }
        }
        return out;
    }
};
struct Scenario{
    std::vector<int> deleted;
    std::vector<double> residual;
};
std::vector<Scenario> scenarios_of(const Instance& g,PathOracle& oracle,int limit){
    std::vector<Scenario> scenarios;
    std::vector<int> subset;
    std::vector<double> x(g.m(),0);
    auto rec=[&](auto&& self,int start,int used)->void{
        if((int)scenarios.size()>=limit)throw std::runtime_error(
            "Scenario limit exceeded; exact lifting is limited to small instances");
        scenarios.push_back({subset,oracle.evaluate(x,true).dist});
        for(int a=start;a<g.m();a++){
            if(used+g.arcs[a].cost>g.budget)continue;
            subset.push_back(a);x[a]=1;
            self(self,a+1,used+g.arcs[a].cost);
            x[a]=0;subset.pop_back();
        }
    };
    rec(rec,0,0);return scenarios;
}
struct Cut{double intercept=0;std::vector<double> gamma;};
struct CutMaker{
    const Instance& g;
    const BigM& bm;
    const std::vector<Pair>& pairs;
    const Groups& groups;
    const Options& opts;
    PathOracle& oracle;
    std::vector<Scenario> scenarios;
    std::vector<double> upper;
    double scenario_seconds=0;
    CutMaker(const Instance& graph,const BigM& bigm,const std::vector<Pair>& p,
             const Groups& groups_,const Options& op,PathOracle& orcl):
        g(graph),bm(bigm),pairs(p),groups(groups_),opts(op),oracle(orcl){
        auto t0=std::chrono::steady_clock::now();
        if(opts.lifting=="exact"||opts.check)
            scenarios=scenarios_of(g,oracle,opts.scenario_limit);
        scenario_seconds=since(t0);
        const auto bounds=distance_upper_bounds(g);
        upper.resize(pairs.size());
        for(int k=0;k<(int)pairs.size();k++)
            upper[k]=bounds[pairs[k].first][pairs[k].second];
        if(!scenarios.empty())
            for(int k=0;k<(int)pairs.size();k++){
                upper[k]=0;
                for(const auto& s:scenarios)upper[k]=std::max(upper[k],s.residual[k]);
            }
    }
    Cut make(const Group& group,const Paths& paths,bool standard=false){
        Cut c;c.gamma.assign(g.m(),0);
        for(int k:group){
            const int w=pairs[k].first;
            double length=0;
            for(int a:paths.arcs[k])length+=g.arcs[a].length;
            c.intercept+=length;
            double cap=std::max(0.0,upper[k]-length);
            for(int a:paths.arcs[k]){
                double M=bm.at(w,a);
                c.gamma[a]+=(standard||opts.lifting=="standard")?M:std::min(M,cap);
            }
        }
        if(opts.lifting=="exact"&&!standard){
            Cut baseline=make(group,paths,true);
            GRBEnv env(true);env.set(GRB_IntParam_OutputFlag,0);env.start();
            GRBModel model(env);
            std::unique_ptr<GRBVar[]> gamma(model.addVars(g.m(),GRB_CONTINUOUS));
            GRBLinExpr obj=0;
            for(int a=0;a<g.m();a++){
                gamma[a].set(GRB_DoubleAttr_LB,0.0);
                gamma[a].set(GRB_DoubleAttr_UB,baseline.gamma[a]);
                obj+=(1.0+1e-5*a)*gamma[a];
            }
            for(const auto& s:scenarios){
                double delta=-c.intercept;
                for(int k:group)delta+=s.residual[k];
                if(delta<=1e-8)continue;
                GRBLinExpr lhs=0;
                for(int a:s.deleted)lhs+=gamma[a];
                model.addConstr(lhs>=delta);
            }
            model.setObjective(obj,GRB_MINIMIZE);
            model.optimize();
            if(model.get(GRB_IntAttr_Status)!=GRB_OPTIMAL)
                throw std::runtime_error("Cut-specific LP not optimal");
            for(int a=0;a<g.m();a++)c.gamma[a]=gamma[a].get(GRB_DoubleAttr_X);
        }
        if(!scenarios.empty()){
            for(const auto& s:scenarios){
                double rhs=c.intercept,actual=0;
                for(int a:s.deleted)rhs+=c.gamma[a];
                for(int k:group)actual+=s.residual[k];
                if(rhs+1e-6*std::max(1.0,actual)<actual)
                    throw std::runtime_error("Benders cut validity test FAILED");
            }
        }
        return c;
    }
};
// Supervalid inequalities on the requested pairs, as the SVI callback of
// apsp_solve (solver.cpp): every integer candidate is evaluated with one
// residual Dijkstra per active root, one residual shortest path to each of its
// destinations; the SVI sum_{supp} x_a >= r+1 cuts the candidate off, with r = 0
// (basic) or the largest r with F + (r largest q_a on supp) <= best, q_a =
// sum_w M(a,w) yhat_aw (cardinality). The best evaluated decision is optimal when
// the search ends infeasible or (compact) when the bound U of the remaining search
// is <= its value (bound_certifies in solver.hpp): the callback then terminates.
struct SviCallback:public GRBCallback{
    const Instance& g;
    const BigM& bm;
    const std::vector<Pair>& pairs;
    PathOracle& oracle;
    const std::string& svi;
    GRBVar* x;
    double best_value=-INF;
    std::vector<double> best_x;
    bool has_best=false;
    long svis=0,evaluated=0;
    std::string error;
    bool bound_test=false,cutoff=false,integral=false;   // bound test: compact only (not covering)
    GRBLinExpr objective;                                // compact objective (cutoff)
    bool bound_stop=false,support_stop=false;   // support: cardinality SVI with rhs |supp|+1
    double stop_bound=NAN;
    SviCallback(const Instance& gg,const BigM& b,const std::vector<Pair>& p,PathOracle& o,
                const std::string& type,GRBVar* xv):g(gg),bm(b),pairs(p),oracle(o),svi(type),x(xv),
                integral(gg.integer_lengths()){}
    void check_bound(double U){
        if(!bound_test||!has_best||bound_stop||support_stop)return;
        if(bound_certifies(U,best_value,integral)){bound_stop=true;stop_bound=U;abort();}   // GRBCallback::abort = GRBterminate
    }
protected:
    void callback() override{
        try{
            if(where==GRB_CB_MIP){check_bound(getDoubleInfo(GRB_CB_MIP_OBJBND));return;}
            if(where==GRB_CB_MIPNODE){check_bound(getDoubleInfo(GRB_CB_MIPNODE_OBJBND));return;}
            if(where!=GRB_CB_MIPSOL)return;
            std::unique_ptr<double[]> xr(getSolution(x,g.m()));
            std::vector<double> xv(g.m());
            for(int a=0;a<g.m();a++)xv[a]=std::round(xr[a]);
            Paths residual=oracle.evaluate(xv,true);   // throws if a requested pair is disconnected
            double value=0,penalized=0;
            for(double d:residual.dist)value+=d;
            for(double d:oracle.evaluate(xv).dist)penalized+=d;
            if(std::fabs(penalized-value)>1e-6*std::max(1.0,value))
                throw std::runtime_error("penalized and residual values differ: the big-M values are "
                                         "not valid, SVIs would be invalid");
            evaluated++;
            if(value>best_value+1e-9){
                best_value=value;best_x=xv;has_best=true;
                if(cutoff)addLazy(objective>=cutoff_rhs(best_value,integral));   // optional objective cutoff
            }
            std::vector<char> supp(g.m(),0);
            std::vector<double> q(g.m(),0);
            for(int k=0;k<(int)pairs.size();k++)
                for(int a:residual.arcs[k]){supp[a]=1;q[a]+=bm.at(pairs[k].first,a);}
            int rhs=1;
            if(svi=="cardinality"){
                std::vector<double> coefs;
                for(int a=0;a<g.m();a++)if(supp[a])coefs.push_back(q[a]);
                std::sort(coefs.rbegin(),coefs.rend());
                double partial=value;
                int r=0;
                for(double c:coefs){
                    if(partial+c>best_value+1e-9)break;
                    partial+=c;r++;
                }
                rhs=r+1;
                // F + Q_|supp| <= f_best: every decision has value <= F + Q_|supp ∩ I| <= f_best
                if(r==(int)coefs.size())support_stop=true;
            }
            GRBLinExpr lhs=0;
            for(int a=0;a<g.m();a++)if(supp[a])lhs+=x[a];
            addLazy(lhs>=rhs);
            svis++;
            if(support_stop)abort();   // the candidate is already cut off by its SVI
            else check_bound(getDoubleInfo(GRB_CB_MIPSOL_OBJBND));
        }catch(GRBException& e){error="callback: "+e.getMessage();abort();}
        catch(std::exception& e){error=std::string("callback: ")+e.what();abort();}
    }
};
GRBTempConstr constraint(const Cut& cut,GRBVar theta,const GRBVar* x){
    GRBLinExpr lhs=theta;
    for(int a=0;a<(int)cut.gamma.size();a++)
        if(cut.gamma[a]!=0.0)lhs-=cut.gamma[a]*x[a];
    return lhs<=cut.intercept;
}
int main(int argc,char** argv){
    Options opts;
    std::map<std::string,std::string> row;
    try{
        opts=arguments(argc,argv);
        row["Code Version"]=code_version();
        row["Model"]=opts.model;
        row["Aggregation"]=opts.model=="benders"?opts.aggregation:"";
        row["Lifting"]=opts.model=="benders"?opts.lifting:"";
        row["Big-M"]=opts.big_m;
        row["SVI"]=opts.svi;
        row["Pairs File"]=opts.pairs;
        Instance g=read_instance(opts.input);
        row["Instance"]=g.name;
        row["n"]=std::to_string(g.n);
        row["m"]=std::to_string(g.m());
        row["Budget"]=std::to_string(g.budget);
        auto pairs=read_pairs(g,opts.pairs);
        auto groups=groups_of(pairs,opts.aggregation);
        std::vector<std::vector<int>> destinations(g.n);
        std::vector<char> active(g.n,0);
        for(auto [w,t]:pairs){destinations[w].push_back(t);active[w]=1;}
        row["Pairs"]=std::to_string(pairs.size());
        row["Roots"]=std::to_string(std::count(active.begin(),active.end(),1));
        // Destination-aware rules depend on the pair set (destinations T_w).
        const bool destination_rule=opts.big_m=="dtop"||opts.big_m=="dflow";
        BigM base;   // destination-aware rules: rooted_top / rooted_flow on the active roots
        BigM bm=destination_rule?compute_destination_big_m(g,opts.big_m,destinations,60.0,&base)
                                :compute_big_m(g,opts.big_m);
        BigMStats st=big_m_stats(g,bm,&active);
        row["Big-M Time"]=fmt(bm.seconds);
        row["Big-M Mean"]=fmt(st.mean);
        row["Big-M Median"]=fmt(st.median);
        row["Big-M Zero Share"]=fmt(st.zero_share);
        if(destination_rule){
            // share of the entries strictly below the root-dependent baseline
            // (rooted_top / rooted_flow, computed with the rule on the active roots)
            long below=0;
            for(int w=0;w<g.n;w++){
                if(!active[w])continue;
                for(int a=0;a<g.m();a++){
                    if(g.arcs[a].cost>g.budget||g.arcs[a].head==w)continue;
                    if(bm.at(w,a)>base.at(w,a)+1e-9)throw std::runtime_error("Destination-aware penalty above its baseline");
                    if(bm.at(w,a)<base.at(w,a)-1e-9)below++;
                }
            }
            row["Below Base Share"]=fmt(st.entries?double(below)/st.entries:std::nan(""));
        }
        auto t_build=std::chrono::steady_clock::now();
        PathOracle oracle(g,bm,pairs);
        CutMaker maker(g,bm,pairs,groups,opts,oracle);
        row["Enumeration Time"]=fmt(maker.scenario_seconds);
        GRBEnv env(true);env.set(GRB_IntParam_OutputFlag,0);env.start();
        GRBModel model(env);
        model.set(GRB_IntParam_OutputFlag,0);
        model.set(GRB_DoubleParam_TimeLimit,opts.time_limit);
        model.set(GRB_IntParam_Threads,opts.threads);
        model.set(GRB_DoubleParam_MIPGap,0.0);
        // --mem-limit: Gurobi stops with status MEM_LIMIT (SoftMemLimit) and
        // writes node files to disk beyond 0.6 of the limit (NodefileStart).
        auto memory=[&](GRBModel& md){
            if(opts.mem_limit>0){
                md.set(GRB_DoubleParam_SoftMemLimit,opts.mem_limit);
                md.set(GRB_DoubleParam_NodefileStart,0.6*opts.mem_limit);
            }
            if(!opts.nodefile_dir.empty())md.set(GRB_StringParam_NodefileDir,opts.nodefile_dir);
        };
        memory(model);
        std::unique_ptr<GRBVar[]> x(model.addVars(g.m(),GRB_BINARY));
        GRBLinExpr budget=0;
        for(int a=0;a<g.m();a++)budget+=g.arcs[a].cost*x[a];
        model.addConstr(budget<=g.budget);
        std::unique_ptr<GRBVar[]> theta;
        std::unique_ptr<GRBVar[]> pi;
        GRBLinExpr compact_objective;
        if(opts.model=="compact"){
            pi.reset(model.addVars(g.n*g.n));
            GRBLinExpr obj=0;
            for(auto [w,t]:pairs)obj+=pi[w*g.n+t];
            for(int w=0;w<g.n;w++)pi[w*g.n+w].set(GRB_DoubleAttr_UB,0);
            for(const auto& root:oracle.requested){
                int w=root.first;
                for(int a=0;a<g.m();a++){
                    const Arc& e=g.arcs[a];
                    if(e.head==w)continue;
                    GRBLinExpr lhs=pi[w*g.n+e.head];
                    if(e.tail!=w)lhs-=pi[w*g.n+e.tail];
                    lhs-=bm.at(w,a)*x[a];
                    model.addConstr(lhs<=e.length);
                }
            }
            model.setObjective(obj,GRB_MAXIMIZE);
            compact_objective=obj;
        }else if(opts.model=="covering"){
            // covering decomposition (Israeli & Wood): master on x only, SVIs as covering cuts
            GRBLinExpr obj=0;
            for(int a=0;a<g.m();a++)obj+=g.arcs[a].cost*x[a];
            model.setObjective(obj,GRB_MAXIMIZE);
        }else{
            theta.reset(model.addVars((int)groups.size()));
            GRBLinExpr obj=0;
            for(int j=0;j<(int)groups.size();j++)obj+=theta[j];
            model.setObjective(obj,GRB_MAXIMIZE);
            std::vector<double> zero(g.m(),0);
            Paths paths=oracle.evaluate(zero);
            for(int j=0;j<(int)groups.size();j++){
                // A safe, nominal finite upper bound for the initial master.
                model.addConstr(constraint(maker.make(groups[j],paths,true),theta[j],x.get()));
                if(opts.lifting!="standard")
                    model.addConstr(constraint(maker.make(groups[j],paths),theta[j],x.get()));
            }
        }
        const bool svi=opts.svi!="off";
        SviCallback cb(g,bm,pairs,oracle,opts.svi,x.get());
        cb.bound_test=opts.model=="compact";
        cb.cutoff=opts.svi_cutoff;
        cb.objective=compact_objective;
        if(svi){
            model.set(GRB_IntParam_LazyConstraints,1);
            model.setCallback(&cb);
        }
        model.update();
        const double build_time=since(t_build)-maker.scenario_seconds;
        row["Build Time"]=fmt(build_time);
        // Pure LP bound, as in apsp_solve: the relaxation is a separate copy
        // (with the same parameters), so the MIP below is not affected.
        double lp_bound=NAN;
        if(opts.model=="compact"&&opts.lp_bound){
            GRBModel lp=model.relax();
            lp.set(GRB_IntParam_OutputFlag,0);
            lp.set(GRB_DoubleParam_TimeLimit,opts.time_limit);
            lp.set(GRB_IntParam_Threads,opts.threads);
            memory(lp);
            lp.optimize();
            row["LP Time"]=fmt(lp.get(GRB_DoubleAttr_Runtime));
            if(lp.get(GRB_IntAttr_Status)==GRB_OPTIMAL)lp_bound=lp.get(GRB_DoubleAttr_ObjVal);
            row["LP Bound"]=fmt(lp_bound);
        }
        auto t_solve=std::chrono::steady_clock::now();
        int rounds=0,cuts=0,status=0;
        double nodes=0;
        bool certified=false;
        std::string certified_by;
        double objective=NAN,bound=NAN,search_bound=NAN;
        std::vector<double> xv(g.m(),0);
        while(true){
            model.optimize();
            status=model.get(GRB_IntAttr_Status);
            nodes+=model.get(GRB_DoubleAttr_NodeCount);
            if(svi){
                // Every candidate is cut off by its own SVI: Gurobi keeps no incumbent and
                // the best evaluated decision (true value f_best) is kept by the callback.
                // It is proven optimal when the remaining search is infeasible or (compact)
                // when the bound U of the remaining search is <= f_best (bound_certifies:
                // in the callback, which terminates, or here at a time limit); otherwise
                // the bound is max(f_best, U) (covering: no bound on the value).
                if(!cb.error.empty())throw std::runtime_error(cb.error);
                if(status==GRB_OPTIMAL)
                    throw std::runtime_error("Gurobi status OPTIMAL in SVI mode (a candidate was not cut off)");
                if(!cb.has_best)throw std::runtime_error("No integer solution was evaluated");
                xv=cb.best_x;
                objective=cb.best_value;
                const bool infeasible=status==GRB_INFEASIBLE||status==GRB_INF_OR_UNBD;
                const bool by_support=!infeasible&&cb.support_stop;
                if(cb.bound_test&&!infeasible&&!by_support){
                    if(cb.bound_stop)search_bound=cb.stop_bound;
                    else try{search_bound=model.get(GRB_DoubleAttr_ObjBound);}catch(GRBException&){}
                }
                const bool by_bound=cb.bound_test&&!infeasible&&!by_support&&
                    (cb.bound_stop||bound_certifies(search_bound,objective,cb.integral));
                certified=infeasible||by_support||by_bound;
                certified_by=infeasible?"infeasible":by_support?"support":by_bound?"bound":"-";
                bound=certified?objective:opts.model=="covering"?INF
                     :std::isnan(search_bound)?NAN:std::max(objective,search_bound);
                break;
            }
            if(model.get(GRB_IntAttr_SolCount)==0)
                throw std::runtime_error("No master incumbent available");
            for(int a=0;a<g.m();a++)xv[a]=std::round(x[a].get(GRB_DoubleAttr_X));
            objective=model.get(GRB_DoubleAttr_ObjVal);
            bound=model.get(GRB_DoubleAttr_ObjBound);
            Paths paths=oracle.evaluate(xv);
            if(opts.model=="compact"){
                certified=(status==GRB_OPTIMAL);
                break;
            }
            std::vector<int> violated;
            for(int j=0;j<(int)groups.size();j++){
                double actual=0;
                for(int k:groups[j])actual+=paths.dist[k];
                if(theta[j].get(GRB_DoubleAttr_X)>actual+1e-6*std::max(1.0,actual))
                    violated.push_back(j);
            }
            if(violated.empty()){
                certified=(status==GRB_OPTIMAL);
                break;
            }
            // Even when lifting is selected, add the active STANDARD path cut;
            // it is tight at this incumbent, guaranteeing finite progress.
            for(int j:violated){
                model.addConstr(constraint(maker.make(groups[j],paths,true),theta[j],x.get()));
                cuts++;
                if(opts.lifting!="standard"){
                    model.addConstr(constraint(maker.make(groups[j],paths),theta[j],x.get()));
                    cuts++;
                }
            }
            ++rounds;
            if(status!=GRB_OPTIMAL){
                certified=false;break;
            }
            if(rounds>100000)throw std::runtime_error("Too many Benders rounds");
        }
        // with check-optimum the time of the cut validation is included (Benders)
        const double solve_time=since(t_solve);
        double actual=0;
        for(double value:oracle.evaluate(xv,true).dist)actual+=value;
        double penalized=0;
        for(double value:oracle.evaluate(xv).dist)penalized+=value;
        if(certified)bound=std::max(bound,actual);
        const std::string status_name=certified?"OPTIMAL":status==GRB_TIME_LIMIT?"TIME_LIMIT":status==GRB_MEM_LIMIT?"MEM_LIMIT":"UNPROVEN";
        row["Status"]=status_name;
        row["Objective"]=fmt(actual);
        row["Bound"]=fmt(bound);
        row["Gap"]=fmt(certified?0.0:(bound-actual)/std::max(1.0,std::fabs(actual)));
        row["Nodes"]=fmt(nodes);
        row["Rounds"]=std::to_string(rounds);
        row["Cuts"]=std::to_string(cuts);
        if(svi){
            row["SVIs Added"]=std::to_string(cb.svis);
            row["Solutions Evaluated"]=std::to_string(cb.evaluated);
            row["Certified By"]=certified_by;
            row["Search Bound"]=fmt(search_bound);
            if(opts.model=="compact")row["SVI Cutoff"]=opts.svi_cutoff?"True":"False";
        }
        row["Solver Time"]=fmt(solve_time);
        row["Total Time"]=fmt(bm.seconds+build_time+solve_time);
        if(opts.model=="compact"&&!svi&&objective>penalized+1e-5*std::max(1.0,penalized))
            throw std::runtime_error("Compact model exceeds penalized objective");
        if(std::fabs(actual-penalized)>1e-5*std::max(1.0,actual))
            throw std::runtime_error("Big-M penalties do not reproduce residual objective");
        if(certified&&std::fabs(objective-actual)>1e-5*std::max(1.0,actual))
            throw std::runtime_error("OPTIMAL master != residual objective");
        if(lp_bound<actual-1e-5*std::max(1.0,actual))
            throw std::runtime_error("LP bound below the value of a feasible decision");
        if(opts.check){
            double optimum=0;
            for(const auto& s:maker.scenarios){
                double v=std::accumulate(s.residual.begin(),s.residual.end(),0.0);
                optimum=std::max(optimum,v);
            }
            row["Enumerated Optimum"]=fmt(optimum);
            if(certified){
                bool match=std::fabs(optimum-actual)<=1e-5*std::max(1.0,optimum);
                row["Matches Optimum"]=match?"True":"False";
                if(!match)throw std::runtime_error("FAIL: mismatch with exhaustive interdiction optimum");
            }
            std::cout<<"enumerated_optimum="<<optimum<<" ";
        }
        if(!opts.summary.empty())write_row(opts.summary,row);
        std::cout<<"status="<<status_name
                 <<" model="<<opts.model<<" aggregation="<<opts.aggregation
                 <<" lifting="<<opts.lifting<<" pairs="<<pairs.size()
                 <<" objective="<<actual<<" master_objective="<<objective
                 <<" rounds="<<rounds<<" cuts="<<cuts<<"\n";
        return certified?0:2;
    }catch(GRBException& e){
        std::cerr<<"ERROR: Gurobi: "<<e.getMessage()<<"\n";
        if(!opts.summary.empty()){
            row["Status"]="EXCEPTION";
            row["Error"]="Gurobi: "+e.getMessage();
            try{write_row(opts.summary,row);}catch(...){}
        }
        return 1;
    }catch(const std::exception& e){
        std::cerr<<"ERROR: "<<e.what()<<"\n";
        if(!opts.summary.empty()){
            if(row["Status"].empty()||row["Status"]=="OPTIMAL")row["Status"]="ERROR";
            row["Error"]=e.what();
            try{write_row(opts.summary,row);}catch(...){}
        }
        return 1;
    }
}
