// Independent equation evaluation: assemble actual Newtonian forces on
// representative bodies, without differentiating the grouped pair potential.
Row oriented_difference(int p, int q) {
    Row row{};
    if(p) row[std::abs(p)-1] += p>0 ? 1 : -1;
    if(q) row[std::abs(q)-1] -= q>0 ? 1 : -1;
    return row;
}

Evaluation evaluate(const Model& model,const Box& v,bool need_jac,bool exclude) {
    Evaluation out;
    Interval potential{},inertia{};
    for(int i=0;i<dim;++i) {
        int representative=-1,axis=-1;
        for(int p=0;p<8 && representative<0;++p) {
            for(int k=0;k<2;++k) if(model.points[p][k]==i+1) {representative=p;axis=k;}
        }
        if(representative<0) throw std::runtime_error("missing representative body");
        auto body=model.points[representative];
        int weight=model.weights[i];
        inertia=inertia+times(square(v[i]),weight);
        out.jac[i][i]=exact(weight);
        for(int j=0;j<8;++j) if(j!=representative) {
            Row xrow=oriented_difference(body[0],model.points[j][0]);
            Row yrow=oriented_difference(body[1],model.points[j][1]);
            Interval dx=linear(xrow,v),dy=linear(yrow,v);
            Interval r2=square(dx)+square(dy);
            if(r2.hi<distance_floor*distance_floor) {
                if(!exclude) throw std::runtime_error("singular representative");
                out.excluded=true;return out;
            }
            if(r2.lo<distance_floor*distance_floor) out.smooth=false;
            r2.lo=std::max(r2.lo,distance_floor*distance_floor);
            Interval inv_r=positive_inverse(positive_sqrt(r2));
            Interval inv2=positive_inverse(r2), inv3=inv_r*inv2;
            // Sum one representative per orbit and halve the double sum.
            if(axis==0 || body[0]==0) potential=potential+times(inv_r,weight/2);
            const Row& row=axis==0 ? xrow : yrow;
            const Row& other=axis==0 ? yrow : xrow;
            if(row==Row{}) continue; // The force component vanishes identically.
            Interval direction=axis==0 ? dx : dy;
            if(other==Row{}) {
                Interval force=direction.lo>=0 ? inv2 : (direction.hi<=0 ? -inv2 : Interval{-inv2.hi,inv2.hi});
                out.force[i]=out.force[i]+times(force,weight);
                if(need_jac) for(int c=0;c<dim;++c) if(row[c])
                    out.jac[i][c]=out.jac[i][c]+times(inv3,2*weight*row[c]);
            } else {
                out.force[i]=out.force[i]+times(direction*inv3,weight);
                if(need_jac) for(int c=0;c<dim;++c) if(xrow[c] || yrow[c]) {
                    Interval dot=times(dx,xrow[c])+times(dy,yrow[c]);
                    Interval factor=exact(row[c])-times(direction*dot*inv2,3);
                    out.jac[i][c]=out.jac[i][c]-times(inv3*factor,weight);
                }
            }
        }
        out.f[i]=times(v[i],weight)-out.force[i];
        if(exclude && misses_zero(out.f[i])) {out.excluded=true;return out;}
    }
    if(exclude && empty(meet(potential,inertia))) out.excluded=true;
    return out;
}
