#pragma once
#include "HandlerPO.h"
#include "../math/PrismHaar.h"

#include <memory>
#include <vector>

// The same θ must have the same estimator in a single-row refinement,
// a packed pilot, a correction and a resumed prefix. Partition a mixed
// packet *before* diffraction. Overlap rows combine two estimates at
// that very angle. No interpolation or fitted coefficient is used here.
class PrismBands {
    typedef std::vector<double> Values;
    struct MatrixSlot { Arr2D* data; std::unique_ptr<Arr2D> total; };
    struct CellSlot { Values* data; Values total; };
    std::vector<MatrixSlot> matrices;
    std::vector<CellSlot> cells;
    std::vector<std::pair<double*,double>> energies;
    ScatteringRange original;
    Values theta, fraction;
    int firstFocus, endUniform, first=0, rows=0;
public:
    PrismBands(const ScatteringRange& grid, const PrismHaar::Band& law)
        : original(grid.zenithStart,grid.zenithEnd,grid.nAzimuth,grid.nZenith),
          firstFocus(grid.nZenith+1),endUniform(0) {
        original.isNonUniform=grid.isNonUniform;
        original.thetaValues=grid.thetaValues;
        for(int i=0;i<=grid.nZenith;++i) {
            theta.push_back(grid.GetZenith(i));
            const double w=law.weight(theta.back());
            if(i && theta[i]<theta[i-1])throw std::invalid_argument("unsorted prism scattering grid");
            fraction.push_back(w);
            if(w>0)firstFocus=std::min(firstFocus,i);
            if(w<1)endUniform=i+1;
        }
        if(firstFocus>grid.nZenith || !endUniform)
            throw std::logic_error("expected a mixed prism packet");
    }
    void bind(Arr2D* data) {
        if(!data)return;
        // Reuse the zeroed full-grid storage for the final sum.
        std::unique_ptr<Arr2D> total(new Arr2D);
        total->Swap(*data);
        matrices.push_back({data,std::move(total)});
    }
    void bind(Values& data) {
        if(data.empty())return;
        if(data.size()!=theta.size()*original.nAzimuth)
            throw std::logic_error("unexpected prism control array length");
        cells.push_back({&data,{}});
        cells.back().total.swap(data);
    }
    void energy(double& x) { energies.push_back({&x,0.}); }
    void start(HandlerPO& handler,bool focused,Values& controlTheta) {
        first=focused?firstFocus:0;
        rows=(focused?int(theta.size()):endUniform)-first;
        ScatteringRange grid(theta[first],theta[first+rows-1],original.nAzimuth,rows-1);
        grid.isNonUniform=true;
        grid.thetaValues.assign(theta.begin()+first,theta.begin()+first+rows);
        handler.SetScatteringSphere(grid);
        handler.CleanJ();
        for(auto& slot:matrices) {
            if(slot.data!=&handler.M && slot.data!=&handler.M_noshadow) {
                Arr2D scratch(grid.nAzimuth+1,rows,4,4);
                slot.data->Swap(scratch);
            }
            slot.data->ClearArr();
        }
        for(auto& slot:cells)slot.data->assign(grid.nAzimuth*size_t(rows),0.);
        if(!controlTheta.empty())controlTheta=grid.thetaValues;
        // Angular re-evaluation is not another orientation sample. Keep the
        // ordinary pass for scalar integrals of mixed packets, exactly once.
        if(focused)for(auto& scalar:energies) {
            scalar.second=*scalar.first;
            *scalar.first=0.;
        }
    }
    void collect(bool focused) {
        const int nAz=original.nAzimuth;
        for(int t=0;t<rows;++t) {
            const int j=t+first;
            const double weight=focused?fraction[j]:1.-fraction[j];
            for(int p=0;p<nAz;++p) {
                for(auto& slot:matrices) {
                    const double* from=slot.data->RawCell(p,t);
                    double* to=slot.total->RawCell(p,j);
                    for(int e=0;e<16;++e)to[e]+=weight*from[e];
                }
                for(auto& slot:cells)
                    slot.total[p*theta.size()+j]+=weight*(*slot.data)[size_t(p)*rows+t];
            }
        }
    }
    void finish(HandlerPO& handler,Values& controlTheta) {
        handler.SetScatteringSphere(original);
        handler.CleanJ();
        for(auto& slot:matrices)slot.data->Swap(*slot.total);
        for(auto& slot:cells)slot.data->swap(slot.total);
        if(!controlTheta.empty())controlTheta=theta;
        for(auto& scalar:energies)*scalar.first=scalar.second;
    }
};
