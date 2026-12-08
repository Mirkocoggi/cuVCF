#pragma once
#include "support/backend.h"
namespace test {
inline std::vector<Fixture> fixtures() {
    std::vector<Fixture> out;
    out.push_back({"core/multiallelic", header() + row(), base()});
    for (const auto& type : {std::string("Integer"), std::string("Float"), std::string("String")}) {
        for (const auto& count : {std::string("1"), std::string("A"), std::string("R")}) {
            // Number=R: the REF value goes to DF1 like Number=1, the ALT values to DF2 like Number=A.
            auto f = base(); const bool alt = count == "A", ref = count == "R";
            std::string value;
            if (type == "Integer") {
                value = alt ? "0,-7" : ref ? "5,0,-7" : "-7";
                if (alt) ints(f.d2.alt_int,"X",{0,-7});
                else if (ref) { ints(f.d1.in_int,"X",{5}); ints(f.d2.alt_int,"X",{0,-7}); }
                else ints(f.d1.in_int,"X",{-7});
            } else if (type == "Float") {
                value = alt ? "0.25,-0.5" : ref ? "0.125,0.25,-0.5" : "0.25";
                if (alt) floats(f.d2.alt_float,"X",{0.25f,-0.5f});
                else if (ref) { floats(f.d1.in_float,"X",{0.125f}); floats(f.d2.alt_float,"X",{0.25f,-0.5f}); }
                else floats(f.d1.in_float,"X",{0.25f});
            } else {
                value = alt ? "alpha,beta" : ref ? "ref,alpha,beta" : "alpha";
                if (alt) strings(f.d2.alt_string,"X",{"alpha","beta"});
                else if (ref) { strings(f.d1.in_string,"X",{"ref"}); strings(f.d2.alt_string,"X",{"alpha","beta"}); }
                else strings(f.d1.in_string,"X",{"alpha"});
            }
            out.push_back({"info/"+type+"/"+count,header(declaration("INFO","X",count,type))+row("X="+value),f});
        }
        for (const auto& count : {std::string("1"),std::string("3"),std::string("A"),std::string("R")}) {
            for (bool prefix : {false,true}) {
                // Number=R: the REF value goes to DF3 like Number=1, the ALT values to DF4 like Number=A.
                auto f = base({"Z"}); const bool alt = count == "A", fixed = count == "3", ref = count == "R";
                if(alt) { alleles(f); if(!prefix) { f.d3.var_id.clear(); f.d3.samp_id.clear(); } }
                if(ref) alleles(f);
                std::string value;
                if(type == "Integer") {
                    value = alt ? "7,9" : fixed ? "7,9,11" : ref ? "3,7,9" : "7";
                    if(alt) ints(f.d4.samp_int,"X",{7,9});
                    else if(fixed) { ints(f.d3.samp_int,"X0",{7}); ints(f.d3.samp_int,"X1",{9}); ints(f.d3.samp_int,"X2",{11}); }
                    else if(ref) { ints(f.d3.samp_int,"X",{3}); ints(f.d4.samp_int,"X",{7,9}); }
                    else ints(f.d3.samp_int,"X",{7});
                } else if(type == "Float") {
                    value = alt ? "0.25,0.5" : fixed ? "0.25,0.5,0.75" : ref ? "0.125,0.25,0.5" : "0.25";
                    if(alt) floats(f.d4.samp_float,"X",{0.25f,0.5f});
                    else if(fixed) { floats(f.d3.samp_float,"X0",{0.25f}); floats(f.d3.samp_float,"X1",{0.5f}); floats(f.d3.samp_float,"X2",{0.75f}); }
                    else if(ref) { floats(f.d3.samp_float,"X",{0.125f}); floats(f.d4.samp_float,"X",{0.25f,0.5f}); }
                    else floats(f.d3.samp_float,"X",{0.25f});
                } else {
                    value = alt ? "a,b" : fixed ? "a,b,c" : ref ? "r,a,b" : "a";
                    if(alt) strings(f.d4.samp_string,"X",{"a","b"});
                    else if(fixed) { strings(f.d3.samp_string,"X0",{"a"}); strings(f.d3.samp_string,"X1",{"b"}); strings(f.d3.samp_string,"X2",{"c"}); }
                    else if(ref) { strings(f.d3.samp_string,"X",{"r"}); strings(f.d4.samp_string,"X",{"a","b"}); }
                    else strings(f.d3.samp_string,"X",{"a"});
                }
                for(auto& c:f.d3.samp_int) c.numb=fixed?3:1;
                for(auto& c:f.d3.samp_float) c.numb=fixed?3:1;
                for(auto& c:f.d3.samp_string) c.numb=fixed?3:1;
                for(auto& c:f.d4.samp_int) c.numb=-1;
                for(auto& c:f.d4.samp_float) c.numb=-1;
                for(auto& c:f.d4.samp_string) c.numb=-1;
                if(fixed) { f.d2.var_id={0}; f.d2.alt_id={0}; f.d2.alt={"C"}; f.d2.numAlt=1; }
                auto meta=declaration("FORMAT","X",count,type);
                if(prefix) { f.d3.sample_GT.push_back({{static_cast<char>(122)},1}); meta=declaration("FORMAT","GT","1","String")+meta; }
                auto input=header(meta,"Z")+row(".",(prefix?"GT:X\t0/1:":"X\t")+value);
                if(fixed) input.replace(input.find("\tC,G\t"),5,"\tC\t");
                out.push_back({"format/"+type+"/"+count+(prefix?"/with_GT":"/alone"),input,f});
            }
        }
    }
    {
        auto f=base(); info_flag flag{}; flag.name="DB"; flag.i_flag={1}; f.d1.in_flag.push_back(flag);
        out.push_back({"info/flag_present",header(declaration("INFO","DB","0","Flag"))+row("DB"),f});
        f.d1.in_flag[0].i_flag={0};
        out.push_back({"info/flag_absent",header(declaration("INFO","DB","0","Flag"))+row(),f});
    }
    {
        auto f=base({"Z","A"});
        f.d3.sample_GT.push_back({{static_cast<char>(1),static_cast<char>(133)},1});
        ints(f.d3.samp_int,"DP",{7,0}); f.d3.samp_int[0].numb=1;
        alleles(f); ints(f.d4.samp_int,"XA",{1,2,3,4}); f.d4.samp_int[0].numb=-1;
        out.push_back({"samples/order_and_alleles",header(declaration("FORMAT","GT","1","String")+declaration("FORMAT","DP","1","Integer")+declaration("FORMAT","XA","A","Integer"),"Z\tA")+row(".","GT:DP:XA\t0|1:7:1,2\t1/1:0:3,4"),f});
    }
    for(const auto& gt: {std::string("./."),std::string(".|.")}) {
        auto f=base({"Z"}); f.d3.sample_GT.push_back({{static_cast<char>(gt=="./."?255:254)},1});
        ints(f.d3.samp_int,"DP",{12}); f.d3.samp_int[0].numb=1;
        out.push_back({"missing/GT_"+(gt=="./."?std::string("unphased"):std::string("phased")),header(declaration("FORMAT","GT","1","String")+declaration("FORMAT","DP","1","Integer"),"Z")+row(".","GT:DP\t"+gt+":12"),f});
    }
    for(const auto& type:{std::string("Integer"),std::string("Float")}) {
        auto f=base({"Z"});
        if(type=="Integer") { ints(f.d3.samp_int,"X0",{missing_int()}); ints(f.d3.samp_int,"X1",{7}); for(auto& c:f.d3.samp_int)c.numb=2; }
        else { floats(f.d3.samp_float,"X0",{missing_float()}); floats(f.d3.samp_float,"X1",{0.5f}); for(auto& c:f.d3.samp_float)c.numb=2; }
        out.push_back({"missing/array_"+type,header(declaration("FORMAT","X","2",type),"Z")+row(".","X\t.,"+(type=="Integer"?std::string("7"):std::string("0.5"))),f});
    }
    {
        auto f=base({"Z"}); ints(f.d3.samp_int,"DP",{12}); f.d3.samp_int[0].numb=1;
        strings(f.d3.samp_string,"XS",{"."}); f.d3.samp_string[0].numb=1;
        out.push_back({"missing/string",header(declaration("FORMAT","DP","1","Integer")+declaration("FORMAT","XS","1","String"),"Z")+row(".","DP:XS\t12:."),f});
    }
    for(const auto& id:{std::string("DP2"),std::string("X1")}) {
        auto f=base({"Z"}); ints(f.d3.samp_int,id,{7}); f.d3.samp_int[0].numb=1;
        std::string meta=declaration("FORMAT",id,"1","Integer"), sample=id+"\t7";
        if(id=="X1") { ints(f.d3.samp_int,"X2",{9}); f.d3.samp_int[1].numb=1; meta+=declaration("FORMAT","X2","1","Integer"); sample="X1:X2\t7:9"; }
        out.push_back({"identifiers/"+id,header(meta,"Z")+row(".",sample),f});
    }
    {
        auto f=base(); floats(f.d2.alt_float,"AF",{0.25f,0.5f}); floats(f.d2.alt_float,"AF2",{0.5f,0.75f});
        out.push_back({"identifiers/AF_and_AF2",header(declaration("INFO","AF","A","Float")+declaration("INFO","AF2","A","Float"))+row("AF=0.25,0.5;AF2=0.5,0.75"),f});
        auto g=base({"Z"}); ints(g.d3.samp_int,"AF20",{7}); ints(g.d3.samp_int,"AF21",{9}); for(auto& c:g.d3.samp_int)c.numb=2;
        out.push_back({"identifiers/array_AF2",header(declaration("FORMAT","AF2","2","Integer"),"Z")+row(".","AF2\t7,9"),g});
    }
    for(const auto& tsa: std::vector<std::pair<std::string,int>>{{"SNV",0},{"insertion",1},{"deletion",2},{"inversion",3}}) {
        auto f=base(); ints(f.d1.in_int,"TSA",{tsa.second});
        out.push_back({"special/TSA_"+tsa.first,header(declaration("INFO","TSA","1","String"))+row("TSA="+tsa.first),f});
    }
    for(const auto& n:{std::string("G"),std::string(".")}) {
        auto f=base({"Z"}); ints(f.d1.in_int,"DP",{12}); ints(f.d3.samp_int,"Y",{9}); f.d3.samp_int[0].numb=1;
        std::string vals=n=="G"?"1,2,3,4,5,6":"1,2";
        out.push_back({"unsupported/isolation_"+(n=="."?std::string("variable"):n),header(declaration("INFO","U",n,"Integer")+declaration("INFO","DP","1","Integer")+declaration("FORMAT","X",n,"Integer")+declaration("FORMAT","Y","1","Integer"),"Z")+row("U="+vals+";DP=12","X:Y\t"+vals+":9"),f,false});
    }
    {
        auto f=base(); ints(f.d1.in_int,"DP",{12});
        out.push_back({"unsupported/info_fixed",header(declaration("INFO","U","2","Integer")+declaration("INFO","DP","1","Integer"))+row("U=1,2;DP=12"),f,false});
    }
    {
        auto f=base();
        f.d1.var_number={0,1}; f.d1.chrom={0,1}; f.d1.chrom_map={{"1",0},{"2",1}};
        f.d1.pos={10,20}; f.d1.id={"rs1","."}; f.d1.ref={"A","T"}; f.d1.qual={half_value(30),half_value(-1)};
        f.d1.filter={0,1}; f.d1.filter_map={{"PASS",0},{"q10",1}};
        f.d2.var_id={0,0,1}; f.d2.alt_id={0,1,0}; f.d2.alt={"C","G","A"}; f.d2.numAlt=3;
        out.push_back({"core/multiple_records_missing_QUAL",header()+row()+"2\t20\t.\tT\tA\t.\tq10\t.\n",f});
    }

    for(const auto& type:{std::string("Integer"),std::string("Float")}) {
        for(bool alt:{false,true}) {
            auto f=base({"Z"}); if(alt) { alleles(f); f.d3.var_id.clear(); f.d3.samp_id.clear(); }
            const auto n=alt?"A":"1";
            if(type=="Integer") {
                if(alt) { ints(f.d2.alt_int,"I",{missing_int(),7}); ints(f.d4.samp_int,"F",{missing_int(),9}); f.d4.samp_int[0].numb=-1; }
                else { ints(f.d1.in_int,"I",{missing_int()}); ints(f.d3.samp_int,"F",{missing_int()}); f.d3.samp_int[0].numb=1; }
            } else {
                if(alt) { floats(f.d2.alt_float,"I",{missing_float(),0.5f}); floats(f.d4.samp_float,"F",{missing_float(),0.25f}); f.d4.samp_float[0].numb=-1; }
                else { floats(f.d1.in_float,"I",{missing_float()}); floats(f.d3.samp_float,"F",{missing_float()}); f.d3.samp_float[0].numb=1; }
            }
            // Missing scalar INFO may be omitted; use omission as the expected textual representation.
            auto info=alt?(type=="Integer"?"I=.,7":"I=.,0.5"):".";
            auto sample=alt?(type=="Integer"?"F\t.,9":"F\t.,0.25"):"F\t.";
            out.push_back({"missing/"+type+(alt?"_A":"_scalar"),header(declaration("INFO","I",n,type)+declaration("FORMAT","F",n,type),"Z")+row(info,sample),f});
        }
    }
    // Number=R with a missing REF value: the ALT values keep their positions.
    for(const auto& type:{std::string("Integer"),std::string("Float")}) {
        auto f=base({"Z"}); alleles(f);
        if(type=="Integer") {
            ints(f.d1.in_int,"I",{missing_int()}); ints(f.d2.alt_int,"I",{7,9});
            ints(f.d3.samp_int,"F",{missing_int()}); f.d3.samp_int[0].numb=1;
            ints(f.d4.samp_int,"F",{9,11}); f.d4.samp_int[0].numb=-1;
        } else {
            floats(f.d1.in_float,"I",{missing_float()}); floats(f.d2.alt_float,"I",{0.5f,0.75f});
            floats(f.d3.samp_float,"F",{missing_float()}); f.d3.samp_float[0].numb=1;
            floats(f.d4.samp_float,"F",{0.25f,0.125f}); f.d4.samp_float[0].numb=-1;
        }
        auto info=type=="Integer"?"I=.,7,9":"I=.,0.5,0.75";
        auto sample=type=="Integer"?"F\t.,9,11":"F\t.,0.25,0.125";
        out.push_back({"missing/"+type+"_R_ref",header(declaration("INFO","I","R",type)+declaration("FORMAT","F","R",type),"Z")+row(info,sample),f});
    }
    // Number=R next to Number=A: both use the same DF2 and DF4 rows.
    {
        auto f=base({"Z"}); alleles(f);
        f.d3.sample_GT.push_back({{static_cast<char>(122)},1});
        ints(f.d1.in_int,"RI",{1}); ints(f.d2.alt_int,"RI",{2,3}); ints(f.d2.alt_int,"AI",{4,5});
        ints(f.d3.samp_int,"RF",{6}); f.d3.samp_int[0].numb=1;
        ints(f.d4.samp_int,"RF",{7,8}); ints(f.d4.samp_int,"AF",{9,10});
        for(auto& c:f.d4.samp_int) c.numb=-1;
        auto meta=declaration("INFO","RI","R","Integer")+declaration("INFO","AI","A","Integer")
                 +declaration("FORMAT","GT","1","String")+declaration("FORMAT","RF","R","Integer")+declaration("FORMAT","AF","A","Integer");
        out.push_back({"combinations/R_and_A",header(meta,"Z")+row("RI=1,2,3;AI=4,5","GT:RF:AF\t0/1:6,7,8:9,10"),f});
    }
    {
        auto f=base({"Z"}); floats(f.d3.samp_float,"F",{0.1f}); f.d3.samp_float[0].numb=1;
        out.push_back({"float/half_precision",header(declaration("FORMAT","F","1","Float"),"Z")+row(".","F\t0.1"),f});
    }
    {
        auto f=base({"Z"}); ints(f.d3.samp_int,"GQX",{4}); ints(f.d3.samp_int,"GQ",{9});
        for(auto& c:f.d3.samp_int)c.numb=1;
        out.push_back({"identifiers/prefix_overlap",header(declaration("FORMAT","GQX","1","Integer")+declaration("FORMAT","GQ","1","Integer"),"Z")+row(".","GQ:GQX\t9:4"),f});
    }
    {
        auto f=base({"Z","A"}); f.d1.var_number={0,1}; f.d1.chrom={0,0}; f.d1.pos={10,20};
        f.d1.id={"rs1","rs2"}; f.d1.ref={"A","T"}; f.d1.qual={half_value(30),half_value(40)}; f.d1.filter={0,0};
        f.d2.var_id={0,0,1}; f.d2.alt_id={0,1,0}; f.d2.alt={"C","G","A"}; f.d2.numAlt=3;
        f.d3.var_id={0,0,1,1}; f.d3.samp_id={0,1,0,1};
        f.d3.sample_GT.push_back({{static_cast<char>(122),static_cast<char>(1),static_cast<char>(255),static_cast<char>(255)},1});
        ints(f.d3.samp_int,"DP",{7,9,11,13}); f.d3.samp_int[0].numb=1;
        out.push_back({"samples/changing_FORMAT",header(declaration("FORMAT","GT","1","String")+declaration("FORMAT","DP","1","Integer"),"Z\tA")+row(".","GT:DP\t0/1:7\t0|1:9")+"1\t20\trs2\tT\tA\t40\tPASS\t.\tDP\t11\t13\n",f});
    }
    {
        auto f=base(); f.d2.alt={"<DEL>","*"};
        auto input=header()+row(); input.replace(input.find("\tC,G\t"),5,"\t<DEL>,*\t");
        out.push_back({"core/symbolic_and_spanning_ALT",input,f});
    }

    {
        auto f=base({"Z"}); ints(f.d1.in_int,"X",{7}); strings(f.d3.samp_string,"X",{"hello"}); f.d3.samp_string[0].numb=1;
        out.push_back({"identifiers/INFO_FORMAT_same_ID",header(declaration("INFO","X","1","Integer")+declaration("FORMAT","X","1","String"),"Z")+row("X=7","X\thello"),f});
    }
    {
        auto f=base(); ints(f.d1.in_int,"DP",{7});
        out.push_back({"header/reordered_attributes",header("##INFO=<Number=1,Type=Integer,ID=DP,Description=\"depth, test\">\n")+row("DP=7"),f});
    }

    // Mix every supported payload type across DF1--DF4. Exercise separators both
    // with and without GT, and keep allele data when GT itself is missing.
    for(int gt_mode=0;gt_mode<3;++gt_mode) {
        auto f=base({"Z"}); alleles(f);
        std::string meta,info,sample,format;
        auto add_info=[&](const std::string& id,const std::string& n,const std::string& type,const std::string& value) {
            meta+=declaration("INFO",id,n,type); if(!info.empty())info+=';'; info+=id+"="+value;
        };
        auto add_format=[&](const std::string& id,const std::string& n,const std::string& type,const std::string& value) {
            meta+=declaration("FORMAT",id,n,type); if(!format.empty()){format+=':';sample+=':';} format+=id;sample+=value;
        };
        if(gt_mode) {
            add_format("GT","1","String",gt_mode==1?"0/1":"./.");
            f.d3.sample_GT.push_back({{static_cast<char>(gt_mode==1?122:255)},1});
        }
        add_info("II","1","Integer","-1"); ints(f.d1.in_int,"II",{-1});
        add_info("IF","1","Float","0.25"); floats(f.d1.in_float,"IF",{0.25f});
        add_info("IS","1","String","hello"); strings(f.d1.in_string,"IS",{"hello"});
        add_info("AI","A","Integer","0,9"); ints(f.d2.alt_int,"AI",{0,9});
        add_info("AF","A","Float","0.5,0.75"); floats(f.d2.alt_float,"AF",{0.5f,0.75f});
        add_info("AS","A","String","a,b"); strings(f.d2.alt_string,"AS",{"a","b"});
        meta+=declaration("INFO","DB","0","Flag"); info+=";DB";
        info_flag flag{};flag.name="DB";flag.i_flag={1};f.d1.in_flag.push_back(flag);
        add_format("SI","1","Integer","0"); ints(f.d3.samp_int,"SI",{0});f.d3.samp_int.back().numb=1;
        add_format("SF","1","Float","-0.5"); floats(f.d3.samp_float,"SF",{-0.5f});f.d3.samp_float.back().numb=1;
        add_format("SS","1","String","text"); strings(f.d3.samp_string,"SS",{"text"});f.d3.samp_string.back().numb=1;
        add_format("VI","2","Integer","7,9"); ints(f.d3.samp_int,"VI0",{7});ints(f.d3.samp_int,"VI1",{9});
        f.d3.samp_int[1].numb=f.d3.samp_int[2].numb=2;
        add_format("VF","2","Float","0.25,0.5"); floats(f.d3.samp_float,"VF0",{0.25f});floats(f.d3.samp_float,"VF1",{0.5f});
        f.d3.samp_float[1].numb=f.d3.samp_float[2].numb=2;
        add_format("VS","2","String","x,y"); strings(f.d3.samp_string,"VS0",{"x"});strings(f.d3.samp_string,"VS1",{"y"});
        f.d3.samp_string[1].numb=f.d3.samp_string[2].numb=2;
        add_format("XI","A","Integer","11,13"); ints(f.d4.samp_int,"XI",{11,13});f.d4.samp_int.back().numb=-1;
        add_format("XF","A","Float","0.25,0.75"); floats(f.d4.samp_float,"XF",{0.25f,0.75f});f.d4.samp_float.back().numb=-1;
        add_format("XS","A","String","p,q"); strings(f.d4.samp_string,"XS",{"p","q"});f.d4.samp_string.back().numb=-1;
        out.push_back({"combinations/all_dataframes_"+std::string(gt_mode==0?"no_GT":gt_mode==1?"with_GT":"missing_GT"),header(meta,"Z")+row(info,format+"\t"+sample),f});
    }
    for(const auto& type:{std::string("Integer"),std::string("Float"),std::string("String")}) {
        for(int missing=0;missing<3;++missing) {
            auto f=base({"Z"}); std::string value;
            for(int i=0;i<3;++i) {
                if(i)value+=',';
                value+=i==missing?".":type=="Integer"?"7":type=="Float"?"0.5":"word";
                auto name="X"+std::to_string(i);
                if(type=="Integer") { ints(f.d3.samp_int,name,{i==missing?missing_int():7});f.d3.samp_int.back().numb=3; }
                else if(type=="Float") { floats(f.d3.samp_float,name,{i==missing?missing_float():0.5f});f.d3.samp_float.back().numb=3; }
                else { strings(f.d3.samp_string,name,{i==missing?".":"word"});f.d3.samp_string.back().numb=3; }
            }
            out.push_back({"missing/positions_"+type+"_"+std::to_string(missing),header(declaration("FORMAT","X","3",type),"Z")+row(".","X\t"+value),f});
        }
    }
    return out;
}
}
