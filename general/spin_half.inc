// Included once by closed_proposal.cpp. Use the same physical move kernels
// as UPMR. The spin path compiles masks and never constructs fictitious hops.
namespace pmr37 {
void SpinModel::diagonal_table(const List& sites,std::vector<double> v) {
    if(sites.size()>20 || v.size()!=(size_t(1)<<sites.size()))
        throw std::invalid_argument("bad local spin table");
    for(size_t bit=1;bit<v.size();bit*=2)
        for(size_t i=0;i<v.size();++i) if(!(i&bit)) {
            double a=v[i], b=v[i+bit];
            v[i]=(a+b)*.5;
            v[i+bit]=(b-a)*.5;
        }
    for(size_t i=0;i<v.size();++i) if(v[i]!=0) {
        List mask;
        for(size_t j=0;j<sites.size();j++)
            if((i>>j)&1) mask.push_back(sites[sites.size()-1-j]);
        diagonal.push_back({v[i],mask});
    }
}

struct SpinHalf::Impl {
    aux::Model model;
    std::unique_ptr<aux::Sampler> sampler;
    std::unique_ptr<aux::BlockUpdate> block;
    std::unique_ptr<aux::Trajectory> timed;
    std::unique_ptr<aux::SpaceTime> cluster;
    std::unique_ptr<aux::Mixing> mix;
    std::vector<Move> menu;

    Impl(const SpinModel& in,double b,int sector,std::uint64_t seed) {
        init_dd();
        auto& m=model;
        if(in.n<1 || sector < -1 || sector>in.n || !(b>0) || !std::isfinite(b)
            || in.hopping.size()!=in.flips.size())
            throw std::invalid_argument("invalid spin model");
        m.nc=in.n;
        m.comps.assign(in.n,{'S',2,1,.5});
        m.fixed_ones=sector;
        m.root0.assign(in.n,0);
        for(int i=0;i<sector;i++) m.root0[i]=1;
        auto validate=[&](int j){
            if(j<0 || j>=in.n) throw std::invalid_argument("bad spin index");
        };
        auto append=[&](const SpinTerm& h, const aux::Disp& d){
            aux::CStr term;
            if(!std::isfinite(h.value.real()) || !std::isfinite(h.value.imag()))
                throw std::invalid_argument("nonfinite coupling");
            for(int j:h.z) validate(j);
            term.coef=h.value;
            term.jw=h.z;
            term.jwc=int(h.z.size()%2);
            term.disp=d;
            term.tag=0;
            m.hs.push_back(std::move(term));
            return int(m.hs.size()-1);
        };
        for(const auto& t:in.diagonal) {
            if(t.value.imag()!=0) throw std::invalid_argument("complex diagonal");
            m.diag.push_back(append(t,{}));
        }
        bool lift=false;
        for(int t=0;t<int(in.flips.size());++t) {
            aux::Disp d;
            for(int j:in.flips[t]) { validate(j); d.emplace_back(j,1); }
            std::sort(d.begin(),d.end());
            if(d.empty() || std::adjacent_find(d.begin(),d.end())!=d.end()
               || !m.lab_of.emplace(d,t).second)
                throw std::invalid_argument("require unique nonzero XOR masks");
            List terms;
            for(auto& h:in.hopping[t]) terms.push_back(append(h,d));
            m.labels.push_back({d,terms,t,0});
            lift|=d.size()<=4;
        }
        m.enable_spin();
        sampler.reset(new aux::Sampler(m,b,seed));
        auto& s=*sampler;
        s.lkap=-std::log(double(in.n));
        mix.reset(new aux::Mixing(s));
        mix->width=2;
        block.reset(new aux::BlockUpdate(s));
        if(in.flips.empty()) { menu={Move::basis,Move::block}; block->make_blocks("sites"); return; }
        // Include pair supports in the untimed sampler. A single spin can
        // be frozen, for instance at fixed magnetization on an XX bond.
        for(int i=0;i<m.nc;++i) block->add_block({i});
        for(auto& d:in.flips) if(d.size()==2) block->add_block(d);
        if(lift) {
            timed.reset(new aux::Trajectory(s,16,1.));
            if(m.nc>1) cluster.reset(new aux::SpaceTime(*timed,false,32,10000));
        }
        int limit=in.flips.size()>64?3:4;
        m.make_templates(limit,s.templ,s.tinv);
        s.make_groups("relations",limit);
        s.init_draw(true);
        s.refresh_mode=0;
        // Long fundamental binary circuits, including winding loops.
        for(auto& g:s.groups) if(g.size()>size_t(limit)) {
            List odd(m.nc);
            aux::Templ t;
            for(int i:g) {
                t.e.emplace_back(i,1);
                for(auto j:m.labels[i].disp) odd[j.first]^=1;
            }
            if(std::find(odd.begin(),odd.end(),1)!=odd.end()) continue;
            t.len=int(g.size());
            s.tinv.push_back(int(s.templ.size()));
            s.templ.push_back(std::move(t));
        }
        s.block_hook=[this](){block->move();};
        for(int i=0;i<int(Move::mixture);++i) {
            auto k=Move(i);
            if((k==Move::timed && !timed) || (k==Move::cluster && !cluster)) continue;
            if((k==Move::composite || k==Move::subcycle) && s.templ.empty()) continue;
            if(k==Move::basis && sector>=0) continue;
            menu.push_back(k);
        }
    }

    void step(Move k) {
        auto& s=*sampler;
        if(k==Move::mixture) k=menu[s.Ri(int(menu.size()))];
        if(model.labels.empty() && k!=Move::block && k!=Move::basis) return;
        if(k==Move::confluent) {
            s.refresh_mode=1;
            s.execute(int(Move::refresh));
            s.refresh_mode=0;
            return;
        }
        if(k==Move::supported_worm) {
            s.supported_worm=true;
            s.execute(int(Move::worm));
            s.supported_worm=false;
            return;
        }
        if(k==Move::block) { if(s.closed) block->move(); return; }
        if(k<=Move::refresh) { s.execute(int(k)); return; }
        if(!s.closed) return;
        switch(k) {
            case Move::timed: if(timed) timed->run(1); break;
            case Move::cluster: if(cluster) cluster->run(0,1); break;
            case Move::bridge: mix->bridge(); break;
            case Move::euler: mix->tour(); break;
            case Move::composite: mix->twice(); break;
            case Move::split_join: mix->triangle(); break;
            case Move::weighted_refresh: mix->refresh(); break;
            default: break;
        }
    }
};

SpinHalf::SpinHalf(const SpinModel& in,double b,int sector,std::uint64_t seed)
    :p(new Impl(in,b,sector,seed)) {}
SpinHalf::~SpinHalf()=default;
double SpinHalf::inverse_temperature() const { return p->sampler->beta; }
int SpinHalf::sector() const { return p->model.fixed_ones; }
bool SpinHalf::closed() const { return p->sampler->closed; }
const List& SpinHalf::state() const { return p->sampler->root; }
const List& SpinHalf::word() const { return p->sampler->word; }
double SpinHalf::diagonal() const { return p->sampler->En[0]; }
// Second derivative of the confluent exponential. A root energy
// is not the mean over residence times of an individual word.
double SpinHalf::energy2() const {
    auto& s=*p->sampler;
    if(!closed()) throw std::logic_error("open word");
    int q=s.q();
    auto& e=s.En;
    double value=e[q]*e[q];
    if(q) {
        double den=s.logG+q*s.lbeta;
        value-=(e[q]+e[q-1])*std::exp(aux::log_dd(e.data(),q,s.beta,s.OW)-den);
        if(q>1) value+=std::exp(aux::log_dd(e.data(),q-1,s.beta,s.OW)-den);
    }
    return value;
}
double SpinHalf::log_weight() const { return p->sampler->logW; }
std::complex<double> SpinHalf::phase() const { return p->sampler->phase(); }
double SpinHalf::check() { return p->sampler->check(); }
void SpinHalf::step(Move k) { p->step(k); }
std::vector<double> SpinHalf::times() {
    if(!p->timed || !closed()) throw std::logic_error("no closed time lift");
    std::vector<double> out;
    for(auto e:p->timed->lift()) out.push_back(e.time);
    return out;
}

bool SpinHalf::load(const List& z,const List& w) {
    auto& s=*p->sampler;
    if(int(z.size())!=s.nc) return false;
    for(int i:z) if(i!=0 && i!=1) return false;
    for(int t:w) if(t<0 || size_t(t)>=p->model.labels.size()) return false;
    if(!p->model.same_sector(z.data())) return false;
    // A zero of the physical single-copy weight can be in the support of
    // a different host (e.g. a replica seam). Leave such a visit untouched.
    if(!s.trace(z,w,s.S2,s.En2,s.A2) || !s.closed_of(s.S2,int(w.size()))) return false;
    s.root=z; s.word=w;
    s.S.swap(s.S2); s.En.swap(s.En2); s.A.swap(s.A2);
    s.closed=true; s.dft=0; s.kstale=s.dstale=true;
    s.refresh_kernel();
    return true;
}

bool SpinHalf::draw(List& z,List& w,std::uint64_t seed,double& ratio,Move k) {
    if(!load(z,w)) return false;
    auto& s=*p->sampler;
    double before=s.logW;
    s.rng.seed(seed);
    if(k==Move::mixture) k=p->menu[s.Ri(int(p->menu.size()))];
    if(k==Move::worm || k==Move::rotation || k==Move::supported_worm) {
        // Fixed power of a reversible mixture. Do not retry on an open
        // endpoint or condition on returning within the budget.
        for(int j=0;j<8;++j)
            step(k==Move::rotation && s.Ri(3)!=0 ? Move::worm : k);
    } else step(k);
    if(!closed() || (s.root==z && s.word==w)) return false;
    ratio=before-s.logW;
    z=s.root;
    w=s.word;
    return true;
}
}
