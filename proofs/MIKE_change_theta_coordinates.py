from sage.all import *
import itertools

Qi = QQ['I']
I = Qi.gen()
Qi = QQ.extension(I**2+1, names=('I',))
I = Qi.gen()

@cached_function
def multindex_to_index(*args):
	r"""
	Input: 4 elements i0,i1,i2,i3 in {0,1}.

	Output: k=i0+2*i1+4*i2+8*i3.
	"""
	if len(args)==4:
		i0,i1,i2,i3=args
	else:
		i0,i1,i2,i3=args[0]
	return i0+2*i1+4*i2+8*i3

@cached_function
def index_to_multindex(k):
	r"""
	Input: 
	- k: integer between 0 and 15.

	Output: binary decomposition of k.
	"""
	L_ind=[]
	l=k
	for i in range(4):
		L_ind.append(l%2)
		l=l//2
	return tuple(L_ind)

def bloc_decomposition(M):
	I1=[0,1,2,3]
	I2=[4,5,6,7]

	A=M[I1,I1]
	B=M[I2,I1]
	C=M[I1,I2]
	D=M[I2,I2]

	return A,B,C,D

def mat_prod_vect(A,I):
	J=[]
	for i in range(4):
		J.append(0)
		for k in range(4):
			J[i]+=A[i,k]*I[k]
	return tuple(J)

def add_tuple(I,J):
	K=[]
	for k in range(4):
		K.append(I[k]+J[k])
	return tuple(K)

def scal_prod_tuple(I,J):
	s=0
	for k in range(4):
		s+=I[k]*J[k]
	return s

def red_mod_2(I):
	J=[]
	for x in I:
		J.append(ZZ(x)%2)
	return tuple(J)

def choose_non_vanishing_index(C,D,zeta):
	for I0 in itertools.product([0,1],repeat=4):
		L=[0 for k in range(16)]
		for J in itertools.product([0,1],repeat=4):
			CJ=mat_prod_vect(C,J)
			DJ=mat_prod_vect(D,J)
			e=-scal_prod_tuple(CJ,DJ)-2*scal_prod_tuple(I0,DJ)

			I0pDJ=add_tuple(I0,CJ)

			L[multindex_to_index(red_mod_2(I0pDJ))]+=zeta**(ZZ(e))
		for k in range(16):
			if L[k]!=0:
				return I0,L


def base_change_theta_dim4(M,zeta):
	
	Z4=Integers(4)
	A,B,C,D=bloc_decomposition(M.change_ring(Z4))

	I0,L0=choose_non_vanishing_index(C,D,zeta)


	N=[L0]+[[0 for j in range(16)] for i in range(15)]
	for I in itertools.product([0,1],repeat=4):
		if I!=(0,0,0,0):
			AI=mat_prod_vect(A,I)
			BI=mat_prod_vect(B,I)
			for J in itertools.product([0,1],repeat=4):
				CJ=mat_prod_vect(C,J)
				DJ=mat_prod_vect(D,J)

				AIpCJ=add_tuple(AI,CJ)
				BIpDJ=add_tuple(BI,DJ)

				e=scal_prod_tuple(I,J)-scal_prod_tuple(AIpCJ,BIpDJ)-2*scal_prod_tuple(I0,BIpDJ)
				N[multindex_to_index(I)][multindex_to_index(red_mod_2(add_tuple(AIpCJ,I0)))]+=zeta**(ZZ(e))

	Fp2=zeta.parent()
	return matrix(Fp2,N)


def is_symplectic_matrix_dim4(M):
	A,B,C,D=bloc_decomposition(M)
	if B.transpose()*A!=A.transpose()*B:
		return False
	if C.transpose()*D!=D.transpose()*C:
		return False
	if A.transpose()*D-B.transpose()*C!=identity_matrix(4):
		return False
	return True



if __name__=="__main__":

    print("\n\n")

    print("Scripts to compute the MIKE change of theta coordinates given a symplectic change of matrix\n")

    print("==" * 40)
    print("Script for lemma F.14\n")

    for x in [3, 11]:
        print("\n")

        v1 = (x + 1)>>2
        v2 = (x - 1)>>1
        print(f"MIKE change of theta coordinates with x= {x}")
        print(f"(x+1)/4 = {v1 % 4} mod 4 and (x-1)/2 = {v2 % 4} mod 4")
        A=matrix(Integers(4),[[0,0,0,0],[0,0,0,0],
        [2,0,-1,0],[0,2,0,-1]]).transpose()
        B=matrix(Integers(4),[[1,0,2,0],[0,1,0,2],
            [0,0,0,0],[0,0,0,0]]).transpose()
        C=matrix(Integers(4),[[v2,0,-v1,0],[0,v2,0,-v1],
            [0,0,0,0],[0,0,0,0]]).transpose()
        D=matrix(Integers(4),[[0,0,0,0],[0,0,0,0],
            [v1,0,v2,0],[0,v1,0,v2]]).transpose()

        M=block_matrix([[A,C],[B,D]])
        if not is_symplectic_matrix_dim4(M):
            print("Error")

        print("N2: ")
        print(M)
        
        N = base_change_theta_dim4(M,I)
        print("M_N2: ")
        print(N)
        
    print("Computed all possible change of theta coordinates for lemma F.14")
    print("Script for Corollary G.15\n")
    A=matrix(Integers(4),[[1,0,0,0],[0,1,0,0],
    [0,0,1,0],[0,0,0,1]]).transpose()
    B=matrix(Integers(4),[[0,0,1,0],[0,0,0,1],
        [1,0,0,0],[0,1,0,0]]).transpose()
    C=matrix(Integers(4),[[0,0,2,0],[0,0,0,2],
        [2,0,0,0],[0,2,0,0]]).transpose()
    D=matrix(Integers(4),[[-1,0,0,0],[0,-1,0,0],
        [0,0,-1,0],[0,0,0,-1]]).transpose()
    
    
        
    M=block_matrix([[A,C],[B,D]])
    if not is_symplectic_matrix_dim4(M):
        print("Error")

    print("Symplectic change of basis is : ")
    print(M)
    
    N = base_change_theta_dim4(M,I)
    print("change of theta coordinates is : ")
    print(N)
    
    print("Computed all possible change of theta coordinates for Corollary G.15")
    print("==" * 40)

    print("Script for Corollary G.17\n")
    A=matrix(Integers(4),[[1,0,0,0],[0,1,0,0],
    [0,0,0,0],[0,0,0,0]]).transpose()
    B=matrix(Integers(4),[[0,0,0,0],[0,0,0,0],
        [0,0,0,1],[0,0,1,0]]).transpose()
    C=matrix(Integers(4),[[0,0,0,0],[0,0,0,0],
        [1,0,0,-1],[0,-1,-1,0]]).transpose()
    D=matrix(Integers(4),[[1,0,0,1],[0,1,-1,0],
        [0,0,0,0],[0,0,0,0]]).transpose()
        
    M=block_matrix([[A,C],[B,D]])
    if not is_symplectic_matrix_dim4(M):
        print("Error")

    print("Symplectic change of basis is : ")
    print(M)
    
    N = base_change_theta_dim4(M,I)
    print("change of theta coordinates is : ")
    print(N)
    
    print("Computed all possible change of theta coordinates for Corollary G.17")
    print("==" * 40)

