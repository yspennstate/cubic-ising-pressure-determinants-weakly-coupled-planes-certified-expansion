// Count simple cubic cycles per site of each even length through 16.
#include <iostream>
#include <cstdlib>
constexpr int L=16,S=32;
long long rooted[L+1]={};
bool used[S*S*S]={};
const int dir[6][3]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
int index3(int x,int y,int z){return (x+16)*S*S+(y+16)*S+z+16;}
void walk(int d,int x,int y,int z){
    if(d>=3&&std::abs(x)+std::abs(y)+std::abs(z)==1)rooted[d+1]++;
    if(d==L-1)return;
    for(auto &a:dir){
        int i=x+a[0],j=y+a[1],k=z+a[2];
        if(d+1+std::abs(i)+std::abs(j)+std::abs(k)>L)continue;
        int m=index3(i,j,k);
        if(used[m])continue;
        used[m]=true;
        walk(d+1,i,j,k);
        used[m]=false;
    }
}
int main(){
    used[index3(0,0,0)]=used[index3(1,0,0)]=true;
    walk(1,1,0,0);
    for(int j=4;j<=L;j+=2)std::cout<<j<<" "<<6*rooted[j]/(2*j)<<"\n";
}
