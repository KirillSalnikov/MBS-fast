#pragma once
// Build convex panels in the same units as the native particle interfaces.
// FEM normalizes a mesh by its box. Only the external file needs rescaling.
namespace mbsprism {
inline eik::Mesh icePanels(const Model& m) {
    if (m.kind==1) return {};
    if (m.kind==0) {
        auto body=eik::Mesh::load(m.file,false,false,true);
        if (!body.convex || body.components!=1 || !body.span || body.panels.size()>256)
            throw std::invalid_argument("expected a single closed convex mesh with a measured Dmax");
        body.length=m.D/body.span;
        // An arbitrary body is averaged over the full sphere.
        body.order=1;body.horizontal=false;body.vertical=false;
        return body;
    }
    using Ring=std::vector<eik::Vec>;
    const double rad=std::acos(-1.)/180.;
    auto hex=[rad](double radius,double z){
        Ring x;
        for(int i=0;i<6;++i)x.push_back({radius*std::cos(i*60*rad),radius*std::sin(i*60*rad),z});
        return x;
    };
    std::vector<Ring> rings,faces;
    if(m.kind==2){
        rings={hex(.5*m.D,-.5*m.H),hex(.5*m.D,.5*m.H)};
        const double tip=.5*m.H+.25*std::sqrt(3.)*m.D*std::tan(62.*rad);
        for(int i=0;i<6;i++)faces.push_back({rings.back()[i],rings.back()[(i+1)%6],{0,0,tip}});
    }else if(m.kind==4){
        for (double t:{180.-32.35,180.-71.81,71.81,32.35})
            rings.push_back(hex(.5*m.D*std::sin(t*rad),.5*m.D*std::cos(t*rad)));
        faces.push_back(rings.back());
    }else throw std::invalid_argument("unknown particle type");
    faces.emplace_back(rings.front().rbegin(),rings.front().rend());
    for(size_t j=1;j<rings.size();++j){
        auto& a=rings[j-1];auto& b=rings[j];
        for(int i=0;i<6;++i){
            int k=(i+1)%6;
            faces.push_back({a[i],a[k],b[k],b[i]});
        }
    }
    auto mesh=eik::Mesh::iceFaces(faces);
    if(!mesh.convex || mesh.components!=1 || mesh.polygonCount!=int(faces.size()) ||
       mesh.horizontal!=(m.kind==4) || !mesh.vertical || mesh.order!=6)
        throw std::invalid_argument("invalid built-in shape or symmetry");
    return mesh;
}
}
