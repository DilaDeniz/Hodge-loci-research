import re
P=32003
NV=14
def parse_poly(s):
    s=s.strip().replace(' ','')
    if s in ('0',''): return {}
    s=s.replace('-','+-')
    if s.startswith('+'): s=s[1:]
    out={}
    for term in s.split('+'):
        if not term: continue
        sign=1
        if term.startswith('-'): sign=-1; term=term[1:]
        coef=1; exp=[0]*NV
        for fac in term.split('*'):
            m=re.fullmatch(r'z\((\d+)\)(?:\^(\d+))?',fac)
            if m:
                exp[int(m.group(1))-1]+=int(m.group(2) or 1)
            else:
                coef*=int(fac)
        key=tuple(exp)
        out[key]=(out.get(key,0)+sign*coef)%P
    return {k:v for k,v in out.items() if v}
def poly_str(p):
    terms=[]
    for e,c in p.items():
        mon="*".join(f"z({i+1})^{x}" for i,x in enumerate(e) if x)
        terms.append(f"{c}*{mon}" if mon else f"{c}")
    return "+".join(terms) if terms else "0"
