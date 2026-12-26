"""Exact finite-field projections. No third-party dependencies."""
from itertools import combinations
from math import comb
from collections import Counter
import json,sys
from pathlib import Path
def ids(x):
 while x:
  i=x&-x;yield i.bit_length()-1;x^=i
def table(A):
 R={}
 for a in A:
  while a:
   i=a.bit_length()
   if i not in R:R[i]=a;break
   a^=R[i]
 return R
def rank(A):return len(table(A))
def kernel(A):
 B={};L=[]
 for i,v in enumerate(A):
  z=1<<i
  while v:
   j=v.bit_length()
   if j not in B:B[j]=v,z;break
   x,y=B[j];v^=x;z^=y
  if not v:L.append(z)
 return L
def dot(A,s):
 r=0
 for i in ids(s):r^=A[i]
 return r
def span(L):
 R=[0]
 for x in L:R.extend([i^x for i in R])
 return R
def gates(data,I):
 O=data['O'];T=data['T'];n=len(data['rows']);w=len(O[0])
 A=[[0]*w for _ in range(n)]
 for i in I:
  for j,a in enumerate(O[i]):
   for y in ids(a):A[y][j]^=T[i]
 return A
def atlas(A):
 w=len(A[0]);n=len(A)
 # row space grouped into w columns of 30 bits, t tensor v
 B=list(table(sum(v<<(30*j)for j,v in enumerate(row))for row in A).values())
 D={}
 for v in range(1,1<<w):
  j=(v&-v).bit_length()-1
  def apply(t):return sum(t<<(30*k)for k in ids(v))
  F=[(x>>(30*j))&((1<<30)-1)for x in B]
  K=kernel([x^apply(t)for x,t in zip(B,F)])
  for t in span([dot(F,c)for c in K])[1:]:D.setdefault(t,[]).append(v)
 return D
def wedge(A,p):
 w=len(A[0]);L=[sum(1<<j for j in s)for s in combinations(range(w),p)]
 U={sum(1<<j for j in s):i for i,s in enumerate(combinations(range(w),p+1))}
 ix=[[(j,30*U[s|(1<<j)])for j in range(w)if not (s>>j&1)]for s in L]
 r=rank(sum(row[j]<<l for j,l in pairs)for pairs in ix for row in A)
 b=comb(w,p+1)-comb(w-2,p+1)
 return [r,b,(r+b-1)//b]
