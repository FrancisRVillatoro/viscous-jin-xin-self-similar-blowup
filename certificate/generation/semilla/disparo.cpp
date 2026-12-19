/* Newton por disparo múltiple. Produce aproximaciones, no certificados.
   mpf_class permite reproducir las semillas sin depender de la aritmética
   de intervalos usada para verificarlas. */
#include <gmpxx.h>
#include <array>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>
#include <algorithm>
#include <sstream>
using R=mpf_class;
using V=std::array<R,3>;
using M=std::array<V,3>;
using J=std::array<R,4>; // valor, tres derivadas
using Tripla=std::array<J,3>;
struct Paso{V res;M A;};
struct Fila{V c;R g;};
struct Term{int n,i,j;R c;};
constexpr int N=96;
using Eje=std::array<V,N+1>;
std::vector<Term> poli;
void leer(){
    std::ifstream fn("../cola/grafo.csv");
    std::string l;
    std::getline(fn,l);
    while(std::getline(fn,l)){
        if(l.empty())continue;
        std::replace(l.begin(),l.end(),',',' ');
        Term a;
        std::istringstream s(l);
        if(!(s>>a.n>>a.i>>a.j>>a.c))throw std::runtime_error("grafo.csv");
        if(a.i<0||a.j<0||a.n<0||std::max({a.n,a.i,a.j})>96)throw std::runtime_error("grado");
        poli.push_back(a);
    }
    if(poli.size()<2) throw std::runtime_error("Falta grafo.csv");
}
Fila borde(const V &v){
    std::array<R,N+1> x,y,t;
    x[0]=y[0]=t[0]=1;
    for(int k=1;k<=N;k++){x[k]=x[k-1]*v[1];y[k]=y[k-1]*v[2];t[k]=t[k-1]/576;}
    Fila a;
    a.g=12*v[0]; a.c[0]=12;
    for(const auto& u:poli){
        R z=u.c*t[u.n];
        a.g-=z*x[u.i]*y[u.j];
        if(u.i)a.c[1]-=z*u.i*x[u.i-1]*y[u.j];
        if(u.j)a.c[2]-=z*u.j*x[u.i]*y[u.j-1];
    }
    return a;
}
J cuadrado(const std::vector<J>&f,int n){
    J res;
    for(int i=0;i<=(n-1)/2 && 2*i<n;i++){
        const J &a=f[i], &b=f[n-i];
        res[0]+=a[0]*b[0];
        for(int j=1;j<=3;j++)res[j]+=a[0]*b[j]+a[j]*b[0];
    }
    for(R&v:res)v*=2;
    if(n%2==0){
        const J&a=f[n/2];
        res[0]+=a[0]*a[0];
        for(int j=1;j<=3;j++)res[j]+=2*a[0]*a[j];
    }
    return res;
}
void desplazar(Tripla&u,const R&r,const R&h,int grado){
    std::vector<J> f(grado+1);
    f[0]=u[0];
    J H=u[1], P=u[2], Q;
    const bool centro=r==0;
    for(int n=0;n<grado;n++){
        const R g=h/(n+1);
        for(int j=0;j<=3;j++){
            f[n+1][j]=g*(P[j]-H[j]+r*f[n][j]/2);
            if(n)f[n+1][j]+=g*h*f[n-1][j]/2;
            H[j]=-g*f[n][j];
        }
        Q=cuadrado(f,centro?n+1:n);
        for(int j=0;j<=3;j++){
            if(centro)P[j]=Q[j]/(n+5);
            else P[j]=g*(Q[j]-(n+4)*P[j])/r;
            u[0][j]+=f[n+1][j];u[1][j]+=H[j];u[2][j]+=P[j];
        }
    }
}
Paso avanza(int s,int i,const V&x,const V&fin,int grado,int sub){
    Tripla u;
    if(i==0){
        u[0][0]=s*x[0];u[0][1]=s;
        u[2][0]=x[0]*x[0]/4;u[2][1]=x[0]/2;
        u[1]=u[2];u[1][0]-=x[1];u[1][2]=-1;
    }else{
        for(int j=0;j<3;j++){u[j][0]=x[j];u[j][j+1]=1;}
    }
    int ns=sub;
    if(i)while(ns*i<8)ns*=2;
    R h=R(1)/(4*ns);
    for(int k=0;k<ns;k++)desplazar(u,R(i)/4+k*h,h,grado);
    Paso p;
    for(int j=0;j<3;j++){
        p.res[j]=u[j][0]-fin[j];
        for(int k=0;k<3;k++)p.A[j][k]=u[j][1+k];
    }
    return p;
}
R norma(const V&x){R m=0;for(auto& y:x)if(abs(y)>m)m=abs(y);return m;}
R producto(const V&x,const V&y){return x[0]*y[0]+x[1]*y[1]+x[2]*y[2];}
void iterar(Eje*sol,int grado,int sub) {
    std::array<Paso,N> p[2];
    std::array<Fila,N+1> f[2];
    R err=0,delta=0;
    for(int k=0;k<2;k++){
        f[k][N]=borde(sol[k][N]);
        if(abs(f[k][N].g)>err)err=abs(f[k][N].g);
        for(int i=N-1;i>=0;i--){
            Paso&t=p[k][i];
            t=avanza(k?-1:1,i,sol[k][i],sol[k][i+1],grado,sub);
            err=std::max(err,norma(t.res));
            Fila&l=f[k][i+1];Fila&w=f[k][i];
            w.g=l.g+producto(l.c,t.res);
            for(int j=0;j<3;j++)for(int q=0;q<3;q++)w.c[j]+=l.c[q]*t.A[q][j];
            R m=norma(w.c);
            if(m==0) throw std::runtime_error("Fila singular");
            w.g/=m;for(auto&v:w.c)v/=m;
        }
    }
    auto &a=f[0][0], &b=f[1][0];
    R det=a.c[0]*b.c[1]-a.c[1]*b.c[0];
    V d;
    d[0]=(b.g*a.c[1]-a.g*b.c[1])/det;
    d[1]=(a.g*b.c[0]-b.g*a.c[0])/det;
    delta=norma(d);
    for(int k=0;k<2;k++){
        V dx=d;
        for(int i=0;i<=N;i++){
            // Impone la fila condensada para no amplificar el redondeo en la propagación directa.
            if(i){
                const Fila& w=f[k][i];
                int best=0;
                for(int j=1;j<3;j++)if(abs(w.c[j])>abs(w.c[best]))best=j;
                dx[best]-=(w.g+producto(w.c,dx))/w.c[best];
            }
            delta=std::max(delta,norma(dx));
            for(int j=0;j<3;j++)sol[k][i][j]+=dx[j];
            if(i<N){
                V nuevo=p[k][i].res;
                for(int j=0;j<3;j++)nuevo[j]+=producto(p[k][i].A[j],dx);
                dx=nuevo;
            }
        }
    }
    std::cout<<std::scientific<<std::setprecision(5)<<"res "<<err<<" paso "<<delta<<" det "<<det<<std::endl;
}
int main(int argc,char**argv){
    if(argc!=8)throw std::runtime_error("./disparo entrada salida bits grado sub pasos cifras");
    mpf_set_default_prec(std::stoi(argv[3]));
    leer();
    Eje sol[2];
    std::ifstream inp(argv[1]);
    inp>>sol[0][0][0]>>sol[0][0][1];
    sol[1][0]=sol[0][0];
    for(int i=1;i<=N;i++)for(auto& eje:sol)for(auto& u:eje[i])inp>>u;
    if(!inp)throw std::runtime_error("lectura de datos");
    for(int i=0;i<std::stoi(argv[6]);i++)iterar(sol,std::stoi(argv[4]),std::stoi(argv[5]));
    std::ofstream out(argv[2]);
    out<<std::scientific<<std::setprecision(std::stoi(argv[7]));
    out<<sol[0][0][0]<<" "<<sol[0][0][1]<<"\n";
    for(int i=1;i<=N;i++){
        for(int k=0;k<2;k++)for(int j=0;j<3;j++)out<<(k+j?" ":"")<<sol[k][i][j];
        out<<"\n";
    }
    return out.good()?0:2;
}
