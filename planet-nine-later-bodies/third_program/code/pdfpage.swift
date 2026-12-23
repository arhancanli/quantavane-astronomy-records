import Foundation
import PDFKit
let a=CommandLine.arguments; let d=PDFDocument(url:URL(fileURLWithPath:a[1]))!
let p=d.page(at:Int(a[2])!-1)!; let s=CGFloat(Double(a[3])!); let r=p.bounds(for:.mediaBox)
let im=p.thumbnail(of:NSSize(width:r.width*s,height:r.height*s),for:.mediaBox)
let rep=NSBitmapImageRep(data:im.tiffRepresentation!)!
try! rep.representation(using:.png,properties:[:])!.write(to:URL(fileURLWithPath:a[4])); print(rep.pixelsWide,rep.pixelsHigh)
