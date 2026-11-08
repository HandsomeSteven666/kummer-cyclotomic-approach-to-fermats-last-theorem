"""Finite scaled-left-inverse certificates over Z/p^2, including rectangular matrices."""
import numpy as np
from exact_cyclotomic_checks import one_null_vector


def left_inverse_mod_prime(matrix,p):
    a=[[int(x)%p for x in row] for row in matrix]
    rows=len(a);cols=len(a[0]) if rows else 0
    transform=[[int(i==j) for j in range(rows)] for i in range(rows)]
    for k in range(cols):
        pivot=next((i for i in range(k,rows) if a[i][k]),None)
        if pivot is None:return None
        a[k],a[pivot]=a[pivot],a[k]
        transform[k],transform[pivot]=transform[pivot],transform[k]
        inv=pow(a[k][k],-1,p)
        a[k]=[x*inv%p for x in a[k]]
        transform[k]=[x*inv%p for x in transform[k]]
        for i in range(rows):
            if i!=k:
                factor=a[i][k]
                a[i]=[(x-factor*y)%p for x,y in zip(a[i],a[k])]
                transform[i]=[(x-factor*y)%p for x,y in zip(transform[i],transform[k])]
    return transform[:cols]


def scaled_left_inverse(matrix,p):
    """Return W*M=p*I mod p^2, or a verified second-level obstruction."""
    modulus=p*p
    a=[[int(x)%modulus for x in row] for row in matrix]
    rows=len(a);cols=len(a[0])
    left=[[int(i==j) for j in range(rows)] for i in range(rows)]
    right=[[int(i==j) for j in range(cols)] for i in range(cols)]
    rank=0
    while rank<cols:
        pivot=next(((i,j) for i in range(rank,rows) for j in range(rank,cols)
                    if a[i][j]%p),None)
        if pivot is None:break
        i,j=pivot;k=rank
        a[k],a[i]=a[i],a[k];left[k],left[i]=left[i],left[k]
        for row in a:row[k],row[j]=row[j],row[k]
        for row in right:row[k],row[j]=row[j],row[k]
        inv=pow(a[k][k],-1,modulus)
        a[k]=[x*inv%modulus for x in a[k]]
        left[k]=[x*inv%modulus for x in left[k]]
        for i in range(rows):
            if i!=k:
                factor=a[i][k]
                a[i]=[(x-factor*y)%modulus for x,y in zip(a[i],a[k])]
                left[i]=[(x-factor*y)%modulus for x,y in zip(left[i],left[k])]
        for j in range(k+1,cols):
            factor=a[k][j]
            for i in range(rows):a[i][j]=(a[i][j]-factor*a[i][k])%modulus
            for i in range(cols):right[i][j]=(right[i][j]-factor*right[i][k])%modulus
        rank+=1
    block=[[a[i][j]//p for j in range(rank,cols)] for i in range(rank,rows)]
    assert all(a[i][j]%p==0 for i in range(rank,rows) for j in range(rank,cols))
    missing=cols-rank
    inv=left_inverse_mod_prime(block,p) if missing else []
    if inv is None:
        null=one_null_vector(block,p)
        transformed=[0]*rank+null
        primitive=[sum(right[i][j]*transformed[j] for j in range(cols))%modulus
                   for i in range(cols)]
        assert any(x%p for x in primitive)
        assert all(sum(int(matrix[i][j])*primitive[j] for j in range(cols))%modulus==0
                   for i in range(rows))
        return {'success':False,'rank_mod_p':rank,'second_level_block':block,
                'primitive_kernel_vector_mod_p_squared':primitive,
                'scope':'At least one Smith exponent >=2 or rank deficiency; not a disproof of FLT.'}
    w0=np.zeros((cols,rows),dtype=np.int64)
    for i in range(rank):w0[i,i]=p
    for i in range(missing):
        for j in range(rows-rank):w0[rank+i,rank+j]=inv[i][j]
    bound=max(rows,cols)*(modulus-1)**2
    assert bound<2**63
    W=(np.array(right,dtype=np.int64)@w0)%modulus
    W=(W@np.array(left,dtype=np.int64))%modulus
    actual=(W@np.array(matrix,dtype=np.int64))%modulus
    assert np.array_equal(actual,p*np.eye(cols,dtype=np.int64))
    return {'success':True,'rank_mod_p':rank,'smith_exponents_zero':rank,
            'smith_exponents_one':missing,'second_level_block':block,
            'scaled_left_inverse':W.tolist(),'identity':'W*M = p*I modulo p^2'}
