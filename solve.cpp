#define REPS 1024
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
int pc,sh; bool small;
thread_local mt19937_64 rng;
inline double un(){return generate_canonical<double,53>(rng);}
inline double gauss(){return normal_distribution<double>()(rng);}
inline double sq(double x){return x*x;}
template<typename V> string arr(const V& a) {
 ostringstream o;o<<setprecision(10)<<"[";int k=0;for(auto x:a)o<<(k++?",":"")<<x;o<<"]";return o.str();
}
string run(int);
#ifndef REPS
#define REPS 128
#endif
int main(int argc,char**argv){
 if(argc<4)return 1;
 pc=atoi(argv[1]);sh=atoi(argv[2]);small=argc>4;
 int nr=small?2:REPS;
 vector<string> rows(nr);
 string out=argv[3];int finished=0;
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<nr;i++){
  long long seed=pc*1000000000LL+sh*1000000+i;
  rng.seed(seed);
  string s=run(i);
  if(s.find(":nan")!=string::npos||s.find(":inf")!=string::npos) abort();
  #pragma omp critical
  {
   rows[i]="{\"seed\":"+to_string(seed)+","+s+"}";
   if(++finished==nr||finished%16==0){
    ofstream f(out+".tmp");f<<"{\"pc\":"<<pc<<",\"shard\":"<<sh<<",\"target\":"<<nr<<",\"replicas\":[";
    int k=0;for(auto& v:rows)if(v.size())f<<(k++?",":"")<<v;
    f<<"]}\n";f.close();if(!f||rename((out+".tmp").c_str(),out.c_str()))abort();
   }
  }
 }
}

const double G=4.30091e-6;
double quant(vector<double>a,double p){if(a.empty())return -1;sort(a.begin(),a.end());return a[(a.size()-1)*p];}
string streams(int i){
 // Periodic local patch in pc. Each stream has a random transverse normal.
 double pristine=.1+.35*un(),bound=.05+.35*un(),disrupted=1-pristine-bound;
 int n=32<<sh;double dist=.0002,L=.05;
 vector<double>d(32);
 for(int j=0;j<n;j++){
  double x=(un()-.5)*L,mu=2*un()-1,w=1e-5*pow(100.,un());
  for(int k=0;k<32;k++){
   double u=x+dist*mu*(k+.5)/32;u-=nearbyint(u/L)*L;
   d[k]+=disrupted/n*L*exp(-.5*sq(u/w))/(sqrt(2*M_PI)*w);
  }
 }
 double s=accumulate(d.begin(),d.end(),0.)/32;
 ostringstream o;o<<"\"streams\":"<<n<<",\"pristine\":"<<pristine<<",\"bound\":"<<bound<<",\"stripped\":"<<disrupted<<",\"stream_avg\":"<<s<<",\"ambient\":"<<s+pristine;
 return o.str();
}
string gap(int idx){
 double slope=1.75+.1*sh,scale=.1+.3*un(),speed=100+180*un(),time=.2+5*un();
 int n=small?200:12000;vector<double>pos(n),dv(n);for(int j=0;j<n;j++)pos[j]=20*((j+.5)/n-.5);
 int count=poisson_distribution<int>(15)(rng);double maxm=0;
 for(int k=0;k<count;k++){
  double m=1e5*pow(1+un()*(pow(1000.,1-slope)-1),1/(1-slope)),b=un(),x=(un()-.5)*20;
  double r=scale*cbrt(m/1.e7);maxm=max(maxm,m);
  for(int j=0;j<n;j++){
   double z=pos[j]-x;z-=20*nearbyint(z/20);
   dv[j]-=2*G*m*z/(speed*(z*z+b*b+r*r));
  }
 }
 vector<int>h(200);
 double v2=0;for(int j=0;j<n;j++){double y=(pos[j]+dv[j]*time*1.022712)/20+.5;y-=floor(y);h[clamp(int(200*y),0,199)]++;v2+=sq(dv[j])/n;}
 if(accumulate(h.begin(),h.end(),0)!=n)abort();
 ostringstream o;o<<"\"slope\":"<<slope<<",\"scale\":"<<scale<<",\"maximum_mass\":"<<maxm<<",\"speed\":"<<speed<<",\"age_Gyr\":"<<time<<",\"rms_kick\":"<<sqrt(v2)<<",\"counts\":"<<arr(h);return o.str();
}
string dwarf(int idx){
 double halo=pow(10.,8+.5*(idx%7)),c=15*pow(halo/1e10,-.1)*exp(.25*gauss());
 double r=cbrt(G*halo/100/.0049);
 ostringstream o;o<<setprecision(9)<<"\"M200\":"<<halo<<",\"R200\":"<<r<<",\"c\":"<<c;
 if(pc==10925){
  double f=.002*pow(10.,1.3*un()),R=.018*r*exp(.45*gauss()),core=sh*.65*R;
  auto v=[&](double x){
   auto u=[](double z){return log1p(z)-z/(1+z);};
   double md=halo*(1-f)*u(c*x/r)/u(c)*(core?tanh(x/core):1),mb=halo*f*(1-(1+x/R)*exp(-x/R));
   return sqrt(G*(md+mb)/x);
  };
  double vo=v(.15*r),ri=.02*r;
  o<<",\"rd\":"<<R<<",\"disk_fraction\":"<<f<<",\"core\":"<<core<<",\"vout\":"<<vo<<",\"rin\":"<<ri<<",\"ratio\":"<<v(ri)/vo;
 }else if(pc==10924){
  double reion=5+sh*1.5,rate=.3+.6*un(),previous=0,gas=0,stars=0,out=0;
  for(int i=0;i<500;i++){
   double z=15*(1-(i+1.)/500),m=halo*exp(-z*rate);
   double cut=z<reion?2.e9*exp(-z*.4):1.e8/pow((1+z)/10,1.5);
   double infall=.16*(m-previous)/(1+sq(cut/m));gas+=infall;
   double massload=pow(1.e11/m,.55);
   int events=poisson_distribution<int>(min(1e6,gas/1e5))(rng);
   double ds=min(100.*events,gas/(1+massload));
   stars+=ds;out+=ds*massload;gas-=ds*(1+massload);previous=m;
  }
  if((stars+out+gas)>.160001*halo)abort();
  o<<",\"reion_z\":"<<reion<<",\"assembly\":"<<rate<<",\"stars\":"<<stars<<",\"gas\":"<<gas<<",\"outflow\":"<<out;
 }else{
  double Ms=pow(10.,5.+.5*(idx%8)),Mg=Ms*3,R=.6*pow(Ms/1e7,.32)*exp(.25*gauss());
  double rp=20.+120*un(),radius=rp+(300-rp)*un(),projected=radius*sqrt(1-sq(un()));
  double host=1e4*pow(2,sh)*pow(rp/50.,-1.7);
  double ram=host*G*1e12*1.5/rp;
  double p0=2*M_PI*G*Ms*Mg/(sq(2*M_PI*R*R)*sq(1.7));
  double z=max(0.,log(p0/ram)/(1+1/1.7))/1.7;
  double fraction=1-exp(-z)*(1+z);
  o<<",\"Ms\":"<<Ms<<",\"Rdisk\":"<<R<<",\"rp\":"<<rp<<",\"projected\":"<<projected<<",\"gas_retained\":"<<fraction<<",\"quenched_proxy\":"<<(fraction<.1);
 }return o.str();
}
string force(int idx){
 double range=.1*pow(10.,sh),amp=idx%32?.01*gauss():0;ostringstream o;o<<"\"range_Mpc\":"<<range<<",\"amplitude\":"<<amp<<",\"modes\":[";
 for(int i=0;i<=24;i++){
  double k=.001*pow(10.,i/6.),b=.01,d=.01,v=.01,u=.01;
  double h=log(100.)/2000;
  for(int j=0;j<2000;j++){
   double a=.01*exp(j*h),mass=.16*b+.84*d;
   double y=amp*sq(k)/(sq(k)+sq(a/range));
   double du=-.5*u+1.5*(mass+.84*d*y),dv=-.5*v+1.5*mass;
   b+=v*h;d+=u*h;u+=du*h;v+=dv*h;
  }
  if(!amp&&abs(u-v)>1.e-10)abort();
  o<<(i?",":"")<<"["<<k<<","<<d/b-1<<","<<u/v-1<<"]";
 }o<<"]";return o.str();
}
string occupancy(int idx){
 double x=5+.5*(idx%9),p=1/(1+exp(-(x-7))),floor=2+.5*sh;
 int count=0,above=0,seen=0;double sel=0;int n=small?40:5000;
 for(int i=0;i<n;i++){
  double mass=x-3+.8*gauss();bool present=un()<p;
  double dist=1+30*un(),lim=3.7+log10(dist)+.25*(x-7);
  double prob=1/(1+exp(-4*(mass-lim)));
  if(present)count++;if(mass>=floor){sel+=prob;if(present){above++;if(un()<prob)seen++;}}
 }
 if(above>count||seen>above)abort();
 ostringstream o;o<<"\"log_stellar\":"<<x<<",\"floor\":"<<floor<<",\"N\":"<<n<<",\"host\":"<<count<<",\"above\":"<<above<<",\"detections\":"<<seen<<",\"model_count_full_occupation\":"<<sel;
 return o.str();
}
string lens(int idx){
 double truth=70,anis=.025*sh,ext=.02*gauss();
 // Gaussian marginalization over unknown common velocity-calibration offset.
 int n=7;vector<double>W(n),Y(n);double sum=0,z=0;
 for(int i=0;i<n;i++){
  double lambda=1+.1*gauss(),ext_i=ext+.03*gauss(),time=truth/(lambda*(1-ext_i))*(1+.015*gauss());
  double kinematic=lambda+anis*.2+.05*gauss();
  Y[i]=time*kinematic*(1-ext_i+.018*gauss());
  W[i]=1/sq(.06*truth);sum+=W[i];z+=W[i]*Y[i];
  if(abs(truth/(lambda*(1-ext_i))*lambda*(1-ext_i)-truth)>1.e-8)abort();
 }
 ostringstream o;o<<"\"common_sigma\":"<<anis<<",\"H0_input\":"<<truth<<",\"est\":"<<z/sum<<",\"independent_se\":"<<sqrt(1/sum)<<",\"common_se\":"<<sqrt(1/sum+sq(truth*anis))<<",\"individual\":"<<arr(Y);return o.str();
}
string run(int idx){
 if(pc==13786)return streams(idx);
 if(pc==105)return gap(idx);
 if(pc==48)return force(idx);
 if(pc==2280)return occupancy(idx);
 if(pc==1791)return lens(idx);
 return dwarf(idx);
}
