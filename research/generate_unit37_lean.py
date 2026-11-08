"""Generate kernel-checkable finite circuit witnesses, with literal intermediate values.

The circuit-to-cyclotomic-ring interpretation is supplied in the mathematical
document, not claimed as a formal algebra theorem in this Std-only file.
"""
from pathlib import Path
import json
from first_case_log_checks import mul

root=Path(__file__).resolve().parent
cert=json.loads((root/'unit37_counterexample.json').read_text(encoding='utf-8'))
nodes=[[1]+[0]*35]+cert['eta_polynomials']
weights=[[0]*17]+[[int(i==j) for i in range(17)] for j in range(17)]
steps=[]


def product(i,j):
    k=len(nodes)
    nodes.append(mul(nodes[i],nodes[j],37))
    weights.append([x+y for x,y in zip(weights[i],weights[j])])
    steps.append([i,j,k])
    return k


def power(i,n):
    if not n:return 0
    if n==1:return i
    b=power(i,n//2)
    s=product(b,b)
    return s if n%2==0 else product(s,i)


acc=0
for i,e in enumerate(cert['exponents_u0']):
    factor=power(i+1,e)
    acc=product(acc,factor)
assert nodes[acc]==cert['u0_reduction']
assert weights[acc]==cert['exponents_u0']
circuit={'nodes':nodes,'weights':weights,'steps':steps,'final_node':acc,
         'scope':'Finite multiplication DAG in F_37[T]/T^36. Exponent weights are integer vectors, not reduced modulo 37.'}
(root/'unit37_circuit.json').write_text(json.dumps(circuit,indent=2)+'\n',encoding='utf-8')


def lean_list(rows):
    return '[\n'+',\n'.join('  ['+', '.join(map(str,row))+']' for row in rows)+'\n]'


text='''import Std

set_option maxHeartbeats 0
set_option maxRecDepth 200000

namespace Unit37Counterexample

def one : List Nat := 1 :: List.replicate 35 0
def zero : List Nat := List.replicate 36 0
def entry (a : List Nat) (i : Nat) : Nat := a.getD i 0
def add (a b : List Nat) : List Nat :=
  (List.range 36).map (fun i => (entry a i + entry b i) % 37)
def timesZeta (a : List Nat) : List Nat :=
  (List.range 36).map (fun i =>
    (entry a i + 37 - (if i = 0 then 0 else entry a (i-1))) % 37)
def zetaPower : Nat → List Nat
  | 0 => one
  | n+1 => timesZeta (zetaPower n)
def geometricSum : Nat → List Nat × List Nat → List Nat × List Nat
  | 0, state => state
  | n+1, state => geometricSum n (add state.1 state.2, timesZeta state.2)
def eta (a : Nat) : List Nat :=
  (geometricSum a (zero, zetaPower (((38-a)*19)%37))).1
def mul (a b : List Nat) : List Nat :=
  (List.range 36).map (fun i =>
    ((List.range (i+1)).map (fun j => entry a j * entry b (i-j))).sum % 37)

def nodes : List (List Nat) := NODES
def weights : List (List Nat) := WEIGHTS
def steps : List (List Nat) := STEPS
def row (m : List (List Nat)) (i : Nat) : List Nat := m.getD i []

theorem eta_inputs : forall i : Fin 17, eta (i.val+2) = row nodes (i.val+1) := by decide

theorem multiplication_trace : forall i : Fin STEP_COUNT,
  let s := row steps i.val
  mul (row nodes (entry s 0)) (row nodes (entry s 1)) = row nodes (entry s 2) := by decide

theorem weight_trace : forall i : Fin STEP_COUNT,
  let s := row steps i.val
  (List.range 17).map (fun j => entry (row weights (entry s 0)) j +
    entry (row weights (entry s 1)) j) = row weights (entry s 2) := by decide

theorem input_weights : forall i j : Fin 17,
  entry (row weights (i.val+1)) j.val = if i=j then 1 else 0 := by decide
theorem initial_node : row nodes 0 = one := by decide
theorem initial_weight : row weights 0 = List.replicate 17 0 := by decide
theorem ordered_steps : forall i : Fin STEP_COUNT,
  let s := row steps i.val
  entry s 2 = i.val+18 ∧ entry s 0 < entry s 2 ∧ entry s 1 < entry s 2 := by decide
theorem final_node : row nodes FINAL_NODE = 33 :: List.replicate 35 0 := by decide
theorem final_weight : row weights FINAL_NODE = VECTOR := by decide

def etaResidue (a : Nat) : Nat :=
  (16 ^ (((38-a)*19)%37) % 149) *
    (((List.range a).map (fun j => 16 ^ j % 149)).sum % 149) % 149
def exponents : List Nat := VECTOR
def u0Residue : Nat :=
  ((List.range 17).map (fun i => etaResidue (i+2) ^ (entry exponents i) % 149)).foldl
    (fun x y => x*y%149) 1
theorem residue : u0Residue = 57 := by decide
theorem normalized_reduction : 33 ^ 36 % 37 = 1 := by decide
theorem nonpower_witness : (57 ^ 36 % 149) ^ 4 % 149 = 104 := by decide
theorem witness_ne_one : (104 : Nat) ≠ 1 := by decide

#print axioms eta_inputs
#print axioms multiplication_trace
#print axioms weight_trace
#print axioms input_weights
#print axioms initial_node
#print axioms initial_weight
#print axioms ordered_steps
#print axioms final_node
#print axioms final_weight
#print axioms residue
#print axioms normalized_reduction
#print axioms nonpower_witness
#print axioms witness_ne_one

end Unit37Counterexample
'''
for key,value in {'NODES':lean_list(nodes),'WEIGHTS':lean_list(weights),
                  'STEPS':lean_list(steps),'STEP_COUNT':str(len(steps)),
                  'FINAL_NODE':str(acc),'VECTOR':str(cert['exponents_u0'])}.items():
    text=text.replace(key,value)
(root/'lean/Unit37Counterexample.lean').write_text(text,encoding='utf-8')
print(f'Generated {len(steps)} finite polynomial multiplication witnesses.')
