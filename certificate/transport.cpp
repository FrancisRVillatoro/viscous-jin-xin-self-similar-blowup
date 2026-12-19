/* Integer adjoint transport on the upper contour.
   Use the full polynomial residual in both variables.
   Each disk has lambda = lambda_c + z/32 with |z| <= 1.
   The mesh file is the only numerical input. */
#include <iostream>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <cstdlib>
#include <string>
#include <vector>
#include "center.hpp"

namespace transport {
using Z = __int128;
using I = long long;
constexpr Z H = Z(1)<<50, Q = Z(1)<<55, W = Z(1)<<23;
constexpr int N = 21, K = 8, arcs = 2*856+73;
static_assert(N==21, "Check the available profile degree");
inline void check(bool valid, int line) {
    if (!valid) {
        std::cerr << "Transport failed at line " << line << std::endl;
        std::abort();
    }
}
#define CHECK(v) check((v), __LINE__)

Z absz(Z a) { return a<0?-a:a; }
Z ceil_ratio(Z a, Z b) { CHECK(a>=0 && b>0); return (a+b-1)/b; }
Z nearest(Z a, Z b) { return a<0?-((-a+b/2)/b):(a+b/2)/b; }
I checked_int(Z x) { CHECK(absz(x)<(Z(1)<<62)); return static_cast<I>(x); }

Z upper_sqrt(Z a) {
    CHECK(a>0 && a<(Z(1)<<82));
    Z x=Z(1)<<41;
    for (; ; ) {
        Z y=(x+a/x)/2;
        if (y>=x) { CHECK(x*x<=a && a<(x+1)*(x+1)); return x+1; }
        x=y;
    }
}

struct C {
    Z x, y;
    C operator+(C a) const { return { x+a.x, y+a.y}; }
    C operator-(C a) const { return { x-a.x, y-a.y}; }
    C operator*(Z d) const { return { x*d, y*d}; }
    C operator*(C a) const { return { x*a.x-y*a.y, x*a.y+y*a.x}; }
    C operator/(Z d) const { return { nearest(x, d), nearest(y, d)}; }
    Z norm1() const { return absz(x)+absz(y); }
};

struct Panel { I m, d, f[21]; Z tail[22]; };
std::vector<Panel> meshes[3];

void read_mesh() {
    std::ifstream in("mesh.txt");
    for (auto& t : meshes) {
        int position=22*256;
        for (int i=0; i<736; i++) {
            Panel l{};
            CHECK(bool(in>>l.m>>l.d));
            CHECK(l.d>=16 && l.d<=256 && 256%l.d==0 && l.m>=129 && l.m<=352);
            CHECK(l.m*256==l.d*position);
            position-=256/l.d;
            for (I& a : l.f) CHECK(bool(in>>a));
            for (int j=20; j>=0; j--) l.tail[j]=l.tail[j+1]+absz(l.f[j]);
            CHECK(l.tail[0]<40*H);
            t.push_back(l);
        }
        CHECK(position==128);
    }
    std::string extra;
    CHECK(!(in>>extra));
}

struct Disk { int re, im; };

Disk midpoint(int i) {
    if (i<856) return {144, 2*i+1};
    if (i<929) return {143-2*(i-856), 1712};
    return {-2, 2*(arcs-i)-1};
}

Z bound_p(C L, int j) {
    Z x=L.x+32*j*j;
    return ceil_ratio(upper_sqrt((x*x+L.y*L.y)*W*W)+W, 32*j);
}

Z growth(const Panel& t, Z p, Z V) {
    Z m=t.m, d=t.d, r=(m-1)*(W/d);
    Z q=ceil_ratio(W*absz(V*V*H*m+8*d*t.f[0]), 2*H*m*V)+
        ceil_ratio(4*d*W*((t.tail[1]+11)*m+absz(t.f[0])), m*(m-1)*H*V);
    Z n=upper_sqrt(r*r+4*(p*p+q*q))-r, den=4*d*W;
    // exp(x) <= 1+x + 3x^2/(2(3-x)), x=n/den.
    CHECK(n>=0 && n<den);
    return H+ceil_ratio(H*n, den)+ceil_ratio(3*H*n*n, 2*den*(3*den-n));
}

struct Row {
    C a[K+1]{}, b[K+1]{}, c[K+1]{};
    Z E=0;
    int scale=0;
};

void step(Row& out, const Panel& t, C L, C D, int u, int V, Z p) {
    const Z m=t.m, d=t.d, h=2*d*d, beta=H/(32*d);
    const Z kD=h/32;
    CHECK(h%32==0 && beta*(32*d)==H);
    // Zero padding for negative powers of x and z.
    C a[K+2][N+4]{}, b[K+2][N+4]{}, c[K+2][N+4]{};
    for (int k=1; k<=K+1; k++) {
        a[k][2]=out.a[k-1]; b[k][2]=out.b[k-1]; c[k][2]=out.c[k-1];
        for (int n=0; n<N; n++) {
            int i=n+2;
            C fc{};
            for (int j=0; j<=n; j++) fc=fc+c[k][i-j]*t.f[j]; // N=21
            C bl=L*b[k][i]+b[k-1][i], bm=L*b[k][i-1]+b[k-1][i-1];
            C dc=D*c[k][i]+c[k-1][i]*2;
            a[k][i+1]=(a[k][i]*(H*n)+fc*2+(bm-bl*m)*beta)/(H*m*(n+1));
            b[k][i+1]=(b[k][i-1]-b[k][i]*m-a[k][i]*(2*d))/(h*(n+1));
            c[k][i+1]=((a[k][i]*m-a[k][i-1])*(2*d)+c[k][i]*(h*n-m*m)
                         +c[k][i-1]*(2*m)-c[k][i-2]-dc*kD)/(h*m*(n+1));
        }
    }
    // Exact defect after clearing m-x from equations one and three.
    Z da=0, db=0, dc=0, ca=0, largest=0;
    for (int k=1; k<=K+1; k++) {
        C A{}, B{}, T{};
        for (int n=0; n<=N; n++) {
            int i=n+2;
            A=A+a[k][i]; B=B+b[k][i]; T=T+c[k][i];
            ca+=c[k][i].norm1();
            C fc{};
            for (int j=0; j<=std::min(n, 20); j++) fc=fc+c[k][i-j]*t.f[j];
            C om=b[k][i]*m-b[k][i-1];
            C om0=b[k-1][i]*m-b[k-1][i-1];
            C ra=(a[k][i+1]*(m*(n+1))-a[k][i]*n)*H+(L*om+om0)*beta-fc*2;
            C rb=b[k][i+1]*(h*(n+1))+a[k][i]*(2*d)+om;
            C rc=(c[k][i+1]*(m*(n+1))-c[k][i]*n)*h
                -(a[k][i]*m-a[k][i-1])*(2*d)
                +(c[k][i]*m-c[k][i-1]*2)*m+c[k][i-2]
                +(D*c[k][i]+c[k-1][i]*2)*kD;
            da+=ra.norm1(); db+=rb.norm1(); dc+=rc.norm1();
            // Coefficients of x^n z^(K+1).
            if (k==K+1) { da+=om.norm1()*beta; dc+=c[k][i].norm1()*(2*kD); }
            // Convolution terms of degree greater than N in x.
            if (n>=N-19) da+=2*c[k][i].norm1()*t.tail[N+1-n];
        }
        // Remaining x^(N+1) and x^(N+2) terms outside the convolution.
        int i=N+2;
        da+=(L*b[k][i]+b[k-1][i]).norm1()*beta;
        if (k==K+1) da+=b[k][i].norm1()*beta;
        db+=b[k][i].norm1();
        dc+=(a[k][i]*(2*d)-c[k][i]*(2*m)+c[k][i-1]).norm1()+c[k][i].norm1();
        out.a[k-1]=A; out.b[k-1]=B; out.c[k-1]=T;
        largest=std::max({ largest, A.norm1(), B.norm1(), T.norm1()});
    }
    // Include the profile error, at most 11/H, in the first component.
    Z err=2*ceil_ratio(da+22*ca, H*(m-1))+2*u*ceil_ratio(db, h)+V*ceil_ratio(dc, h*(m-1));
    Z next_error=ceil_ratio(growth(t, p, V)*(err+out.E), H);
    CHECK(largest>0 && next_error>=0);
    // Rescale by powers of two. Charge rounding to the weighted error.
    Z mul=1, div=1;
    while (largest*mul<Q) { mul*=2; out.scale--; }
    while (largest>=2*Q*div) { div*=2; out.scale++; }
    CHECK(mul<=256 && div<=256);
    for (int j=0; j<=K; j++) {
        out.a[j]=(out.a[j]*mul)/div;
        out.b[j]=(out.b[j]*mul)/div;
        out.c[j]=(out.c[j]*mul)/div;
    }
    out.E=ceil_ratio(next_error*mul, div)+(div==1?0:(K+1)*(2+2*u+V));
    CHECK(out.E<(Z(1)<<62));
}

std::string arc(int index) {
    Disk s=midpoint(index);
    C L={32+s.re, s.im}, D={128+2*s.re, 2*s.im};
    // Minimize the bound for the weighted logarithmic norm.
    int u=1;
    for (int j=2; j<=8; j++) {
        if (bound_p(L, j)<bound_p(L, u)) u=j;
    }
    const Z p=bound_p(L, u);
    std::ostringstream stream;
    // Emit three rows and their corresponding regular columns per arc.
    for (int which=0; which<3; which++) {
        Row row;
        row.a[0]={ Q, 0};
        int previous=1, corrections=0;
        for (const auto& t : meshes[which]) {
            int V=which==0?1:(t.m>2*t.d && t.m<=6*t.d?5:2);
            if (V>previous) row.E=ceil_ratio(row.E*V, previous);
            // At r=14 use 5e-20 per component, covering twice 2.4e-20.
            if (t.m==14*t.d) {
                Z sa=row.E;
                for (auto& x : row.a) sa+=x.norm1();
                row.E+=ceil_ratio((2*u+V)*sa, Z(2)*1000000000*10000000000LL);
                corrections++;
            }
            step(row, t, L, D, u, V, p);
            previous=V;
        }
        CHECK(corrections==1);
        long long reg[2][3][3]{};
        regular_columns(which, s.re, s.im, reg);
        stream << index << ' ' << which << ' ' << s.re << ' ' << s.im
               << ' ' << u << ' ' << previous << ' ' << row.scale
               << ' ' << checked_int(row.E);
        for (int j=0; j<=K; j++) {
            for (C v : { row.a[j], row.b[j], row.c[j]})
                stream << ' ' << checked_int(v.x) << ' ' << checked_int(v.y);
        }
        for (auto& a : reg)
            for (auto& b : a)
                for (auto c : b)
                    stream << ' ' << c;
        stream<<'\n';
    }
    return stream.str();
}
} // namespace transport

int main() {
    using namespace transport;
    read_mesh();
    std::vector<std::string> records(arcs);
    #pragma omp parallel for schedule(dynamic)
    for (int i=0; i<arcs; i++) {
        records[i]=arc(i);
    }
    for (auto& x : records) std::cout<<x;
}
