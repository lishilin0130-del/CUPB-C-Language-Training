#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define PI 3.1415926

float *ric(int nt,float dt,float fpeak);
void caltime(float *t,int nx,float dx,float fx,float depth,float vel,float sx);
int main()
{
	//1.变量声明
	int nt,nx,it,ix,nt0;
	float dt,fpeak,dx,fx,sx,depth,vel,*rt,**data,*t;
	char vfpar[100],vfout[100];
	FILE *fp;
	//2.读取参数
	printf("Please input the filename of parameters:");
	scanf("%s",vfpar);
	fp=fopen(vfpar,"r");
	fscanf(fp,"vfout=%s\n",vfout);
	fscanf(fp,"nt=%d\n",&nt);
	fscanf(fp,"dt=%f\n",&dt);
	fscanf(fp,"fpeak=%f\n",&fpeak);
	fscanf(fp,"nx=%d\n",&nx);
	fscanf(fp,"dx=%f\n",&dx);
	fscanf(fp,"fx=%f\n",&fx);
	fscanf(fp,"depth=%f\n",&depth);
	fscanf(fp,"vel=%f\n",&vel);
	fscanf(fp,"sx=%f\n",&sx);
	fclose(fp);
	
	printf("nt=%d,dt=%f,fpeak=%f\n",nt,dt,fpeak);
	//3.生成子波
	rt=ric(nt,dt,fpeak);
	//4.分配内存
	data=(float **)malloc(sizeof(float *)*nx);
	for(ix=0;ix<nx;ix++)
	{
		data[ix]=(float *)malloc(sizeof(float)*nt);
		for(it=0;it<nt;it++) data[ix][it]=0.;
	}
	
	t=(float *)malloc(sizeof(float)*nx);
	for(ix=0;ix<nx;ix++) t[ix]=0.;
	//5.计算旅行时
	caltime(t,nx,dx,fx,depth,vel,sx);
	
	for(ix=0;ix<nx;ix++)
	{
		nt0=(int)(t[ix]/dt+0.5);
		for(it=0;it<nt;it++) data[ix][it]=rt[it-nt0];
	}
	//6.输出文件
	fp=fopen(vfout,"wb");
	for(ix=0;ix<nx;ix++)
	{
		fwrite(data[ix],sizeof(float),nt,fp);
	}
	fclose(fp);
	return 0;
}

float *ric(int nt,float dt,float fpeak)
{
	int it;
	float t,tmp1,tmp2,*wl;
	wl=(float *)malloc(sizeof(float)*nt);
	for(it=0;it<nt;it++)
	{
		t=it*dt-1./fpeak;
		tmp1=PI*fpeak*t;
		tmp2=tmp1*tmp1;
		wl[it]=(1-2*tmp2)*exp(-tmp2);
	}
	return wl;
}
 
void caltime(float *t,int nx,float dx,float fx,float depth,float vel,float sx)
{
	int ix;
	float gx,x;
	for(ix=0;ix<nx;ix++)
	{
		gx=fx+ix*dx;
		x=gx-sx;
		t[ix]=(sqrt(x*x+4*depth*depth))/vel;
	}
}

